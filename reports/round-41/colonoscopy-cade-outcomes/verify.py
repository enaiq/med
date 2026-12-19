#!/usr/bin/env python3
"""Read and audit open colorectal CADe clinical publications; no patient-level data."""
from pathlib import Path
from statistics import NormalDist
from fractions import Fraction
from decimal import Decimal
import argparse, json, math, re, hashlib, html, subprocess, unicodedata

here=Path(__file__).resolve().parent
pa=argparse.ArgumentParser()
pa.add_argument("--raw-dir",type=Path)
pa.add_argument("--initialize",action="store_true")
o=pa.parse_args()
z=NormalDist().inv_cdf(.975)

def flat(t):
    return " ".join(unicodedata.normalize("NFKC",html.unescape(t)).split())

def dehtml(t):
    return flat(re.sub(r"<[^>]*>"," ",re.sub(r"(?is)<(?:script|style)\b.*?</(?:script|style)>","",t)))

pblocks=["Pathology","Polyp location","Polyp shape","Polyp size category","Adenoma location","Adenoma shape","Adenoma size category"]

def extract(pdf):
    content=subprocess.check_output(["pdftotext","-layout",str(pdf),"-"],text=True)
    pg=content.split("\f")
    data=[]; groups={}
    g="Pathology"
    assert "Table 2" in pg[3] and "Table 3" in pg[4]
    for line in pg[3].splitlines():
        s=unicodedata.normalize("NFKC",line).replace("\x07","")
        for f in pblocks:
            if s.strip().startswith(f):
                g=f
                m=re.match(r"^\s*"+re.escape(f)+r"\s{2,}(<?[\d.]+)(?:\s|$)",s)
                if m: groups[g]=m[1]
        m=re.match(r"^\s*(\S.+?)\s+(\d+)\s+\(([\d.]+)\)\s+(\d+)\s+\(([\d.]+)\)\s+(<?[\d.]+)",s)
        if m:
            nm,a,b,c,d,p=m.groups()
            data.append({"block":g,"label":nm,"routine":{"events":int(a),"percent":b},"CADe":{"events":int(c),"percent":d},"P":p})
    assert len(data)==31 and set(groups)==set(pblocks)
    means={}
    for l in pg[4].splitlines():
        m=re.match(r"^\s*(PDR|ADR|Mean number of detected polyp|Mean number of detected adenoma)\s+([\d.]+)\s+([\d.]+)\s+(<?[\d.]+)\s+([\d.]+)[†‡]\s+([\d.]+) to ([\d.]+)",l)
        if m: means.setdefault(m[1],[]).append(list(m.groups()[1:]))
    assert all(len(means[k])==2 for k in means) and len(means)==4, means
    assert "Poisson regression was applied" in content
    assert "covariate adjusted models were not considered" in flat(
        subprocess.check_output(["pdftotext","-raw",str(pdf),"-"],text=True))
    return {"table2":data,"table2_groups":groups,"table3":[[n,v[0]] for n,v in means.items()],
            "table4":[[n,v[1]] for n,v in means.items()]}

def native(d):
    f=d/"gut-pmc.pdf"; s=extract(f)
    s["sha256"]={f.name:hashlib.sha256(f.read_bytes()).hexdigest()}
    t=d/"tandem-formal.pdf"
    s["sha256"][t.name]=hashlib.sha256(t.read_bytes()).hexdigest()
    suite=subprocess.check_output(["pdftotext","-layout",str(t),"-"],text=True)
    clean=flat(subprocess.check_output(["pdftotext","-raw",str(t),"-"],text=True))
    assert "calculated 95% exact binomial confidence intervals" in clean
    assert "randomized 382 patients" in clean
    t2=suite.split("Analysis of Per-Lesion Miss Rate",1)[1].split("NOTE:",1)[0]
    t6=suite.split("Analysis by Patient Findings",1)[1].split("NOTE:",1)[0]
    def rx(part, line):
        return [list(map(int,m)) for m in re.findall(line+r"\s+(\d+)\s+(\d+)",flat(part))]
    pass1=rx(t2,"Detected at first pass")
    pass2=rx(t2,"Detected at second pass")
    assert len(pass1)==len(pass2)==4
    s["tandem_tables"]={"t2_first_then_second_counts_by_row_routine_then_AI":[pass1,pass2],
       "t6_first_pass_cases":rx(t6,"Detected at first pass")[0],
       "t6_second_pass_first_detection":rx(t6,"Detected at second pass for the first time")[0]}
    assert all(k in flat(t6) for k in ("25.76 (19.46–32.06)","17.95 (12.40–23.50)",".258"))
    assert "50.00 ( 19.30 to 119.30)" in flat(t2).replace("\x05"," ")
    for n,P in {
      "bei2019.html":[r"在检测出腺瘤的患者中",r"0\.31和0\.53",r"有422个腺瘤"],
      "cma2026-detail.html":[r"息肉漏诊率低至12\.98%,AMR低至13\.89%",r"7\.14%",r"42\.11%"],
      "cma2023-official.html":[r"发生致死性间隔期结直肠癌的风险将降低5%"],
    }.items():
        x=dehtml((d/n).read_text())
        for w in P: assert re.search(w,x),(n,w)
    for n,P in {
      "bioc-2019.json":[r"536 were randomised",r"522 were randomised",r"185vs102",r"77vs58",r"114vs52",r"ChiCTR-DDD-17012221"],
      "bioc-tandem.json":[r"second-pass colonoscopy divided by the total",r"13\.89%",r"40\.00%",r"12\.98%",r"45\.90%",r"ChiCTR1900023086"],
      "bioc-blind.json":[r"132 \(28%\) of 478",r"165 \(34%\) of 484",r"ChiCTR1800017675"],
      "bioc-endo.json":[r"58 \(16%\) of 355",r"54 \(17%\) of 324",r"ChiCTR1900021984"],
    }.items():
        ds=json.loads((d/n).read_text())
        x=" ".join(flat(x["text"]) for e in ds for q in e["documents"] for x in q["passages"])
        for w in P: assert re.search(w,x),(n,w)
    return s

if o.initialize:
    assert o.raw_dir
    (here/"source-values.json").write_text(json.dumps(native(o.raw_dir),ensure_ascii=False,indent=2)+"\n")
S=json.loads((here/"source-values.json").read_text())
if o.raw_dir: assert native(o.raw_dir)==S

def fmt(x):return round(float(x),9)
def fmtall(v):return [fmt(x) for x in v]
def tol(v):
    return Fraction(1,2*10**(len(v.split('.')[-1]) if '.' in v else 0))
def matches(v,q):
    if v.startswith('<'): return q<float(v[1:])
    return abs(float(v)-q)<float(tol(v))+1e-14
def integer_numer(n,r):
    lo=Fraction(Decimal(r))-tol(r)
    hi=Fraction(Decimal(r))+tol(r)
    return [i for i in range(max(0,math.floor(lo*n)),math.ceil(hi*n)+1) if lo<=Fraction(i,n)<hi]
def toprob(x):
    return math.erfc(abs(x)/math.sqrt(2))
def poisson(a,b,n0,n1):
    if not a and not b:return (None,1.0,None,None)
    r=(b/n1)/(a/n0)
    se=math.sqrt(1/a+1/b)
    return (r,toprob(math.log(r)/se),r*math.exp(-z*se),r*math.exp(z*se))
def OR(a,b,n0,n1):
    r=(b/(n1-b))/(a/(n0-a))
    se=math.sqrt(1/a+1/b+1/(n0-a)+1/(n1-b))
    return (r,toprob(math.log(r)/se),r*math.exp(-z*se),r*math.exp(z*se))
def pearson(a,b,n0,n1):
    t=(a+b)/(n0+n1)
    if t in (0,1):return 1.
    return toprob((b/n1-a/n0)/math.sqrt(t*(1-t)*(1/n0+1/n1)))
def exact(a,b,n0,n1):
    tot=a+b
    dom=[math.comb(n0,k)*math.comb(n1,tot-k) for k in range(max(0,tot-n1),min(n0,tot)+1)]
    pr=math.comb(n0,a)*math.comb(n1,b)
    return sum(x for x in dom if x<=pr)/sum(dom)
def chisq(groups):
    chunks=[(a,b) for a,b in groups if a+b]
    n0,n1=map(sum,zip(*chunks))
    N=n0+n1
    x=0.
    for a,b in chunks:
        k=a+b
        x+=(a-k*n0/N)**2/(k*n0/N)+(b-k*n1/N)**2/(k*n1/N)
    df=len(chunks)-1
    if df%2:
        A=.5
        p=math.erfc(math.sqrt(x/2))
    else:
        A=1.
        p=math.exp(-x/2)
    while A<df/2:
        p+=math.exp(-x/2+A*math.log(x/2)-math.lgamma(A+1))
        A+=1
    return x,df,p

counts=[0]*3
calc=[]
groups={}
for t in S["table2"]:
    g=t["block"]
    a,b=[t[k]["events"] for k in ("routine","CADe")]
    groups.setdefault(g,[]).append((a,b))
    n0,n1=(160,262) if g.startswith("Adenoma") else (269,498)
    pvals=[poisson(a,b,536,522)[1],pearson(a,b,n0,n1),exact(a,b,n0,n1)]
    hit=[matches(t["P"],p) for p in pvals]
    counts=[a+int(b) for a,b in zip(counts,hit)]
    calc.append({**t,"Poisson_wald_using_all_colonoscopies_536_522":fmt(pvals[0]),
                 "Pearson_fraction_using_all_lesions_in_the_group":fmt(pvals[1]),
                 "Fisher_fraction_using_all_lesions_in_the_group":fmt(pvals[2]),"matches":hit})
assert counts[0]==31
global_tests={}
for g,row in groups.items():
    v=chisq(row)
    shown=S["table2_groups"][g]
    global_tests[g]={"P_printed":shown,"P_Pearson_homogeneity":fmt(v[2]),"matches":matches(shown,v[2]),"chi_square":fmt(v[0]),"df":v[1],
      "total":list(map(sum,zip(*row)))}

printed={}
for tn,n0,n1 in [("table3",536,522),("table4",293,292)]:
    printed[tn]={}
    for k, row in S[tn]:
        a,b=integer_numer(n0,row[0]),integer_numer(n1,row[1])
        assert len(a)==len(b)==1,(tn,k,a,b)
        a,b=a[0],b[0]
        model=OR if k in ("ADR","PDR") else poisson
        v=model(a,b,n0,n1)
        printed[tn][k]={"counts_from_formatted_ratio":[a,b],"P_or_estimate_or_CI_printed":[*row[2:]],"p_and_est_and_CI_from_counts":[fmt(v[1]),fmt(v[0]),fmt(v[2]),fmt(v[3])]}
        if tn=="table3" and k.startswith("Mean"):
            solutions=[]
            for u in range(a-12,a+13):
                for w in range(b-20,b+21):
                    p2=poisson(u,w,n0,n1)
                    if all(matches(d,q) for d,q in zip(row[3:],p2[:1]+p2[2:])):
                        solutions.append([u,w])
            printed[tn][k]["integer_solutions_near_this_row_matching_reported_FC_and_CI"]=solutions
assert printed["table3"]["Mean number of detected polyp"]["counts_from_formatted_ratio"]==[269,498]
assert printed["table3"]["Mean number of detected adenoma"]["counts_from_formatted_ratio"]==[166,278]

def wald_ci(p,n):
    h=z*math.sqrt(p*(1-p)/n)
    return [p-h,p+h]
def exact_ci(k,n):
    def cdf(i,p):
        return sum(math.comb(n,y)*p**y*(1-p)**(n-y) for y in range(i+1))
    def inverse(i,q):
        lo,hi=0.,1.
        for _ in range(48):
            m=(lo+hi)/2
            if cdf(i,m)>q:lo=m
            else:hi=m
        return (lo+hi)/2
    return [inverse(k-1,.975) if k else 0.,inverse(k,.025) if k<n else 1.]

def wald_extract(pct,lo,hi,cap):
    rs=[]
    for n in range(1,cap+1):
        for k in range(max(0,math.floor((float(pct)-.005)*n/100)),min(n,math.ceil((float(pct)+.005)*n/100))+1):
            p=k/n
            d=z*math.sqrt(p*(1-p)/n)
            if all(matches(w,100*x) for w,x in zip((pct,lo,hi),(p,p-d,p+d))):
                rs.append([k,n])
    return rs

tandem=[]
for label,pct,l,h,n_all,rr,col in [
  ("adenoma AI first","13.89","8.24","19.54",184,0,1),
  ("adenoma routine first","40.00","31.23","48.77",185,0,0),
  ("polyp AI first","12.98","9.08","16.88",184,1,1),
  ("polyp routine first","45.90","39.65","52.15",185,1,0)]:
    sol=wald_extract(pct,l,h,1200)
    assert len(sol)==1, (label,sol)
    a,b=[pv[rr][col] for pv in S["tandem_tables"]["t2_first_then_second_counts_by_row_routine_then_AI"]]
    assert sol[0]==[b,a+b]
    tandem.append({"label":label,"printed_percent_and_CI":[pct,l,h],"lesion_level_Wald_witness":sol[0],
                   "exact_binomial_CI_pct":fmtall(100*x for x in exact_ci(b,a+b)),
                   "people_analyzed":n_all,"integer_events_if_misread_as_person_rate":[i for i in range(n_all+1) if matches(pct,100*i/n_all)]})

t6=[]
for i,(all_n,pct,l,h) in enumerate([(185,"25.76","19.46","32.06"),(184,"17.95","12.40","23.50")]):
    first,extra=[S["tandem_tables"][k][i] for k in ("t6_first_pass_cases","t6_second_pass_first_detection")]
    n=first+extra
    p=extra/n
    t6.append({"missed_and_any_adenoma_people":[extra,n],"all_analyzed_people":all_n,
       "published_percent_and_CI":[pct,l,h],"point_estimate_percent":fmt(100*p),
       "sample_Wald_CI_using_all_people":fmtall(100*x for x in wald_ci(p,all_n)),
       "printed_point_Wald_CI_using_all_people":fmtall(100*x for x in wald_ci(float(pct)/100,all_n)),
       "same_point_Wald_CI_using_positive_people":fmtall(100*x for x in wald_ci(p,n)),
       "exact_CI_using_positive_people":fmtall(100*x for x in exact_ci(extra,n))})
    assert all(matches(d,100*q) for d,q in zip((l,h),wald_ci(float(pct)/100,all_n)))
out={
 "cohort_attrition": {"screened_eligible_before_procedure":1130,"during_colonoscopy_removed_by_group":[31,41],
    "analyzed_group_sizes":[536,522],"figure2_randomized_group_sizes_visual_transcription":[567,563],
    "figure2_exclusions_failed_procedure_ibd_crc":[[15,3,13],[18,2,21]]},
 "t2_findings":{"row_fit_order":["rate Wald Poisson","lesion percentage Pearson","lesion percentage Fisher"],"fit_counts":counts,"within_block_homogeneity":global_tests,"rows":calc},
 "tables_3_4":printed,
 "t3_counterfactual_using_t2_adenoma_counts":fmtall(poisson(160,262,536,522)),
 "sum_adenoma_counts_t2_and_t3":[422,444],
 "beg_report_means_given_detected_patients_conditional_always_at_least_1":{"using_t2":[fmt(Fraction(160,109)),fmt(Fraction(262,152))],"using_t3":[fmt(Fraction(166,109)),fmt(Fraction(278,152))]},
 "tandem_tables_2_and_6":{"randomized_group_sizes_figure1":[190,192],"analyzed_group_sizes":[185,184],
   "lesion_level_direct_table2_counts_and_Wald_CI_match":tandem,"patient_level_table6_CI":t6},
 "abstract_above_five_mm_adenomas":{"counts_from_size_rows":[58,77],"rate_Wald_P":fmt(poisson(58,77,536,522)[1])},
 "trial_identity_positive_controls":[{
    "trial":"ChiCTR1800017675 CADe-DB", "randomized":[502,508],"analyzed":[478,484],"cases":[132,165],
    "risk_OR_CI_P":fmtall(OR(132,165,478,484))},
   {"trial":"ChiCTR1900021984 ENDOANGEL ITT","randomized":[349,355],"cases":[27,58],"risk_OR_CI_P":fmtall(OR(27,58,349,355))},
   {"trial":"ChiCTR1900021984 ENDOANGEL PP","analyzed":[318,324],"cases":[26,54],"risk_OR_CI_P":fmtall(OR(26,54,318,324))}]
}
print(json.dumps(out,ensure_ascii=False,indent=2))

