#!/usr/bin/env python3
"""Re-read the original numerical tables and reproduce discrepancies with Python stdlib + Poppler."""
import argparse, hashlib, html, json, math, re, subprocess, unicodedata
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--raw-dir", type=Path)
parser.add_argument("--initialize", action="store_true", help="freeze source extraction from --raw-dir")
parser.add_argument("--output", type=Path)
args = parser.parse_args()

def flatten(s):
    return " ".join(html.unescape(unicodedata.normalize("NFKC", s)).translate(str.maketrans("·∙−", "..–")).split())

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def readpdf(p):
    return subprocess.check_output(["pdftotext", "-layout", str(p), "-"], text=True).split("\f")

def page(pages, kw):
    pp = [(i,s) for i,s in enumerate(pages,1) if kw in s]
    assert len(pp) == 1, (kw, [i for i,s in pp])
    return pp[0]

def rownums(page_text):
    out = []
    for line in page_text.splitlines():
        cols = re.split(r" {2,}", line.strip())
        if len(cols) < 6:
            continue
        cols = [flatten(s) for s in cols[-6:]]
        if all(re.fullmatch(r"[0-9 .]+", s) for s in cols):
            out.append([int(s.replace(" ", "")) if i % 2 == 0 else float(s) for i,s in enumerate(cols)])
    return out

def parse_src(raw):
    names = ("incidence-att1.pdf", "survival-att1.pdf", "survival-AAM.pdf")
    files = {n:raw/n for n in names}
    origin, supp, aam = [readpdf(files[n]) for n in names]
    io = next((i,flatten(s)) for i,s in enumerate(origin,1) if "78,827 new cases" in flatten(s))
    assert io[0] == 20 and "76,468 (97.01%)" in io[1]
    ic = re.search(r"([\d,]+) new cases of cancer in children and adolescents aged 0–19 years were identified between 2018 and 2020. After quality control, ([\d,]+)", io[1])
    ic = [int(x.replace(",","")) for x in ic.groups()]
    nt = page(supp,"Table 1: Distribution of new cases:")
    assert nt[0] == 7
    region_text = supp[nt[0]]
    breakdown = rownums(nt[1])
    assert len(breakdown) == 19, breakdown
    regions = rownums(region_text)
    assert len(regions) == 4, regions
    t6 = page(supp,"Table 6: Absolute differences of 5-year observed survival")
    assert t6[0] == 19
    adj = []
    for line in t6[1].splitlines():
        cols = re.split(r" {2,}", line.strip())
        if len(cols) != 6:
            continue
        n0,p0,n1,p1,d = [flatten(s) for s in cols[1:]]
        if re.fullmatch(r"\d[\d ]*",n0) and n1.replace(" ","").isdigit():
            adj.append([cols[0],int(n0.replace(" ","")),float(p0.split("%")[0]),int(n1.replace(" ","")),float(p1.split("%")[0]),float(d)])
    assert len(adj) == 7, adj
    ctab = page(supp,"Appendix Table 6: Within-region survival differences")
    assert ctab[0] == 28
    contrasts = []
    for line in ctab[1].splitlines():
        s = flatten(line)
        if "% (" not in s:
            continue
        nums = [float(x) for x in re.findall(r"\d+\.\d+",s)]
        if nums:
            assert len(nums) == 9
            contrasts.append(nums)
    assert len(contrasts) == 12, contrasts
    coverage = page(supp,"A total of 99 708 cancer cases diagnosed between 2018 and 2020 were registered in the NCPCS")
    assert coverage[0] == 7, coverage[0]
    s = flatten(coverage[1][:1900])
    for pat in ("99 708","82.3%","81.8–82.8","121 145","120 466–121 826"):
        assert pat in s, (pat,s)
    aams = [flatten(re.sub(r"(?m)^[ \t]*\d{1,4}[ \t]+", "", s)) for s in aam]
    assert any("95% CI (using the bootstrap method)" in s for s in aams)
    assert any("13.4% [13.3–13.5]) than in children (11.7% [11.7–11.8])" in s for s in aams)
    govp = raw/"bjincidence.html"
    if govp.exists():
        s = flatten(re.sub(r"<[^>]*>", " ", govp.read_text()))
        assert "我国共有121145名" in s and "被诊断" in s, s[s.find("121145")-25:s.find("121145")+80]
    return {"pdf_sha256":{n:digest(p) for n,p in files.items()},"incidence_identified_then_quality_included":ic,
      "full_table1_year_sex_age_type":breakdown, "sdi_source_table1":regions,
      "sampling_expected_incidence_95UI":[120466,121826], "methods10_table6":adj,
      "province_contrast_appendix_table6":contrasts}

p = HERE/"source-values.json"
if args.initialize:
    assert args.raw_dir
    src = parse_src(args.raw_dir)
    p.write_text(json.dumps(src,ensure_ascii=False,indent=2)+"\n")
src = json.loads(p.read_text())
if args.raw_dir:
    assert parse_src(args.raw_dir) == src, "native extraction mismatches one or more frozen values"

def f(x):
    return round(x,6)

def counts(rows):
    return [[x[i] for i in [0,2,4]] for x in rows]
def kl(a,b):
    return sum(x/sum(a)*math.log((x/sum(a))/(y/sum(b))) for x,y in zip(a,b))
def zbench(N,p1,p2):
    # Both p>.5, take the upper edge of each 1-decimal published rounding bin.
    p1,p2 = (p1+.05)/100, (p2+.05)/100
    q=lambda p: math.sqrt(p*(1-p))
    return 200*NormalDist().inv_cdf(.975)*(q(p1)+q(p2))/math.sqrt(N)
def zdifferent(n1,n2,p1,p2):
    ps = [(p+.05)/100 for p in [p1,p2]]
    return 200*NormalDist().inv_cdf(.975)*math.sqrt(sum(x*(1-x)/n for x,n in zip(ps,[n1,n2])))

tab = counts(src["full_table1_year_sex_age_type"])
years,sex,ages,cancers = tab[:3],tab[3:5],tab[5:7],tab[7:]
assert all(a-b==c for a,b,c in years+ages+cancers)
N,R,U = map(sum,zip(*years))
assert list(map(sum,zip(*ages))) == list(map(sum,zip(*cancers))) == [N,R,U]
assert sum(r[1] for r in sex) == R-4 and [x[0]-x[1]-x[2] for x in sex] == [2,2]
regions = counts(src["sdi_source_table1"])
signed = [x-y for x,y,z in regions]
positive = [max(0,x) for x in signed]
assert positive == [z for x,y,z in regions] and sum(signed)==U
shares = [round(100*x/sum(positive),1) for x in positive]
assert shares == [x[5] for x in src["sdi_source_table1"]]
r0,r1 = src["sampling_expected_incidence_95UI"]
adj=[]
for row in src["methods10_table6"]:
    label,n0,p0,n1,p1,d = row
    x,y,z = [int(round(10*v)) for v in [p0,p1,d]]
    # Ranges in units of 0.05 percentage point; inclusive endpoints are conservative.
    abs_min = max(0,2*abs(x-y)-2)
    abs_max = 2*abs(x-y)+2
    can = max(abs_min,2*z-1) <= min(abs_max,2*z+1)
    adj.append({"row":label,"absolute_difference_from_points_pp":f(abs(p0-p1)),
       "difference_compatible_with_rounded_survival_pp":[abs_min/20,abs_max/20],
       "reported_difference_rounding_bin_pp":[(2*z-1)/20,(2*z+1)/20],"bins_intersect":can})
assert [x["row"] for x in adj if not x["bins_intersect"]]==["0–14","Upper-middle"]
sizes = [x[3] for x in src["methods10_table6"][-4:]]
assert sum(sizes) == 95189
labels = [x[0] for x in src["methods10_table6"][-4:]]
disp=[]
for i,v in enumerate(src["province_contrast_appendix_table6"]):
    p1,l1,h1,p2,l2,h2,d,l,h = v
    n = sizes[i%4]
    width = f(h-l)
    minwidth = zbench(n,p1,p2)
    maxprintwidth = width+.1
    disp.append({"age":["0–19","0–14","15–19"][i//4],"sdi":labels[i%4],
      "province_survival_pp":[p1,p2],"printed_gap_ci_pp":[l,h],"printed_gap_width_pp":width,
      "entire_parent_region_n":n,"fixed_province_Greenwood_Wald_width_lower_ref_pp":f(minwidth),
      "rounded_display_width_upper_ref_pp":f(maxprintwidth),"width_ref_ratio":f(minwidth/maxprintwidth)})
assert all(x["width_ref_ratio"]>1 for x in disp)
assert all(n1+n2==95189 for n1,n2 in [(src["methods10_table6"][1][3],src["methods10_table6"][2][3])])
result = {"incidence_estimated_year_cases":[x[0] for x in years],"incidence_estimated_total":N,
          "incidence_identified_qc_then":[*src["incidence_identified_then_quality_included"]],
          "followup_raw_registered_analysis_cases":[R,95189],"followup_excluded":R-95189,
          "raw_coverage_pct":f(100*R/N),"raw_coverage_propagating_only_model_UI_pct":[f(100*R/r1),f(100*R/r0)],
          "final_analysis_as_pct_of_model_estimate":f(100*95189/N),
          "regional_signed_residual":signed,"regional_printed_residual":positive,
          "residual_by_year_then_sdi":[sum(signed),sum(positive)],"regional_printed_residual_shares_percent":shares,
          "high_SDI_registry_national_ratio_pct":f(100*regions[0][1]/regions[0][0]),
          "kl_divergence_using_natural_log_of_type_distribution":
          {"coverage_to_national":f(kl([x[1] for x in cancers],[x[0] for x in cancers])),
           "uncovered_to_national":f(kl([x[2] for x in cancers],[x[0] for x in cancers])),
           "national_to_coverage":f(kl([x[0] for x in cancers],[x[1] for x in cancers])),
           "national_to_uncovered":f(kl([x[0] for x in cancers],[x[2] for x in cancers]))},
          "survival_adjustment_compatibility":adj,"fixed_province_reference":disp,
          "independent_high_vs_low_reference_all_age_width_pp":f(zdifferent(sizes[0],sizes[-1],84.9,72.6)),
          "2019_2020_model_same_age_total":sum(x[0] for x in years[1:])}
out=json.dumps(result,ensure_ascii=False,indent=2)+"\n"
if args.output:
    args.output.write_text(out)
else:
    print(out,end="")

