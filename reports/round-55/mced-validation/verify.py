#!/usr/bin/env python3
"""Reconstruct public aggregate statistics; keep workbook subject columns out of output."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree as ET

P=Path(__file__).resolve().parent
pa=argparse.ArgumentParser(description=__doc__)
pa.add_argument("--raw-dir",type=Path)
args=pa.parse_args()
X=json.loads((P/"source-values.json").read_text())

def exactly_display(x,n,z):
    # Strict interior of displayed rounding cell; hits at an exact tie are reported separately.
    return abs(100*x/n-z)<.05-1e-10
def pct(x,n): return 100*x/n
def bin_cdf(k,n,p):
    # Stable for the n and 95% intervals in this delayed-independent test.
    if p<=0: return 1.
    if p>=1: return float(k>=n)
    if k<0: return 0.
    lg=math.lgamma(n+1)
    return sum(math.exp(lg-math.lgamma(i+1)-math.lgamma(n-i+1)+i*math.log(p)+(n-i)*math.log1p(-p)) for i in range(k+1))
def invert_cdf(k,n,target):
    a=0.;b=1.
    for _ in range(57):
        p=(a+b)/2
        if bin_cdf(k,n,p)>target:a=p
        else:b=p
    return (a+b)/2
def clopper(k,n):
    lo=0. if k==0 else invert_cdf(k-1,n,.975)
    hi=1. if k==n else invert_cdf(k,n,.025)
    return [100*lo,100*hi]
def metric(k,n,printed=None):
    c=clopper(k,n); p=pct(k,n)
    return dict(num=k,denom=n,percent=p,clopper_pearson_95=c,printed=printed,
                rounded_match=[round(i,1)==q for i,q in zip([p]+c,printed)] if printed else None)

ph=X["panseer"]; th=X["thunder"]; out={}
old=ph["both_thresholds_interval_scores"]
assert all(ph["supplementary_note_1_cutoff"]<=s<ph["method_cutoff"] for s in old)
train,test=ph["published_table_1"]
n=test["n"][1]; k=test["workbook_correct"][1]
out["panseer"]={
 "prediagnosis":{"results_paragraph":ph["paragraph_prediagnosis"],"training_plus_test":train["n"][2]+test["n"][2],"held_out_num_denom":[test["workbook_correct"][2],test["n"][2]],
                 "held_out_0_to_1": [ph["prediagnosis_year_bucket"]["Leave-Out"][v][0] for v in ("positive","n")],
                 "held_out_3_to_4":[ph["prediagnosis_year_bucket"]["Leave-Out"][v][3] for v in ("positive","n")],
                 "held_out_excluding_0_to_1":[test["workbook_correct"][2]-20,test["n"][2]-21]},
 "table1_group_metrics_0_581":[[metric(k,n) for k,n in zip(row["workbook_correct"],row["n"])] for row in (train,test)],
 "both_cutoff_results_postdiagnosis":[metric(k,n),metric(k-len(old),n)],
 "percent_point_change":pct(k-len(old),n)-pct(k,n),
 "years_2_to_3_small_rounding_check":metric(29,31,ph["reported_test_year_2_3"]),
 "changed_scores_without_sample_keys":old
}
d=th["s3_stage_denominators"]
model=[]; fg=th["independent_Fig3D_full_matrices"]
assert fg[4]==th["independent_Fig3D_ovary_row"]
assert [sum(x[i] for x in d) for i in range(4)]==th["stage_totals"]
assert sum(sum(row) for row in d)==473
assert sum(th["figure_1_prospective_enrolled"])-sum(th["figure_1_age_matched"])==1498
assert sum(th["figure_1_age_matched"])-sum(th["figure_1_quality_exclusions"])==946
for i,g in enumerate(th["s3_stage_detected"]):
    num=sum(sum(row) for row in g)
    assert all(all(0<=x<=y for x,y in zip(a,b)) for a,b in zip(g,d))
    age=th["s4_age_ovary_detected"][i]
    assert sum(x[0] for x in age)==sum(g[4]);assert sum(x[1] for x in age)==sum(d[4])==73
    sex=th["s4_sex_positive_ovary_omitted"][i]
    assert sex[0][1]+sum(d[4])==th["table_1_independent_cancer_sex"][0] and sex[1][1]==275
    fc=sex[0][0]+sum(g[4]); fm=sex[0][1]+sum(d[4])
    assert fc+sex[1][0]==num
    s4n=sum(x[0] for x in th["s4_specificity_by_sex"][i])
    s4d=sum(x[1] for x in th["s4_specificity_by_sex"][i]);assert s4d==473
    assert [sum(x[j] for x in g) for j in range(4)]==([40,48,117,122] if i==0 else [51,57,123,124])
    s1=metric(num,473,th["printed_intervals_percent"][i]["sen"])
    s2=metric(s4n,s4d,th["printed_intervals_percent"][i]["spe"])
    assert s1["rounded_match"]==([True]*3 if i==0 else [True,False,False])
    assert s2["rounded_match"]==[True]*3
    model.append(dict(sensitivity=s1,specificity=s2,early_stages_I_II=metric(sum(sum(z[:2]) for z in g),201),
                        women=metric(fc,fm),men=metric(*sex[1]),women_published_subgroup=metric(*sex[0]),
                        women_ovarian=metric(sum(g[4]),73),
                        male_minus_female_full=pct(*sex[1])-pct(fc,fm),
                        male_minus_female_ovary_excluded=pct(*sex[1])-pct(*sex[0])))
n=sum(sum(row) for row in fg);k=sum(fg[i][i] for i in range(len(fg)))
assert n==327 and k==272
tp2=[k2 for k2 in range(n+1) if exactly_display(k2,n,th["tpo_1_tpo_2"][1])];assert tp2==[300]
assert len([k for k in range(506) if exactly_display(k,505,98.9)])==0
out["thunder"]={
 "mcdbt_1_2":model,"tpo_1_2_detected": [metric(k,n),metric(tp2[0],n)],"tpo_1_2_full_cancer":[pct(k,473),pct(tp2[0],473)],
 "age_matched_total":1010,"analyzed_total":946,"enrolled_total":2508,
 "simulated_survival_absolute":[x-th["usual_care_five_year"] for x in th["simulated_five_year_MCDBT1"]],
 "simulated_survival_relative_percent":[pct(x-th["usual_care_five_year"],th["usual_care_five_year"]) for x in th["simulated_five_year_MCDBT1"]],
 "intersecting_centers":th["shared_centers_original_supp_p2"]
}

def compact(text):
    return re.sub(r"\s+", "", unicodedata.normalize("NFKC",text).replace("\u00ad","").replace("–","-").replace("−","-"))
def rows_docx(p):
    with ZipFile(p) as z: doc=ET.fromstring(z.read("word/document.xml"))
    q=lambda x: "".join(t.text or "" for t in x.findall(".//{*}t"))
    return doc, [[list(map(q,tr.findall("./{*}tc"))) for tr in el.findall("./{*}tr")] for el in doc.findall(".//{*}tbl")]
def raw_text(path,fmt):
    if fmt=="pdf": return subprocess.check_output(["pdftotext","-layout",str(path),"-"],text=True)
    if fmt=="docx": return " ".join(rows_docx(path)[0].itertext())
    if fmt=="xml": return " ".join(ET.parse(path).getroot().itertext())
    if fmt=="html":
        from html.parser import HTMLParser
        import html
        class Vis(HTMLParser):
            def __init__(self): super().__init__();self.x=[]
            def handle_data(self,d): self.x.append(d)
        t=path.read_text();t=html.unescape(re.sub(r"\\u([0-9A-Fa-f]{4})",lambda m:chr(int(m[1],16)),t))
        h=Vis();h.feed(t)
        return " ".join(h.x)+" "+t
    return path.read_text()
if args.raw_dir:
    refs=json.loads((P/"sources.json").read_text())
    raw_checks={}; all_misses={}
    for entry in refs["machine_inputs"]:
        path=args.raw_dir/entry["file"]; b=path.read_bytes(); sha=hashlib.sha256(b).hexdigest()
        if entry["format"] not in ("xlsx","jpg"):
            t=compact(raw_text(path,entry["format"])).lower()
            misses=[x for x in entry["anchors"] if compact(x).lower() not in t]
            if misses: all_misses[entry["file"]]=misses
        elif entry["format"]=="jpg":
            assert b[:2]==b"\xff\xd8" and sha==entry["sha256"], path
        raw_checks[path.name]={"bytes":len(b),"sha256":sha,"anchors":len(entry["anchors"]),"frozen_file_sha256_match":sha==entry["sha256"]}
    assert not all_misses, all_misses
    # Only use split, cancer stratum, time bin, released score and screening call.
    import openpyxl
    wb=openpyxl.load_workbook(args.raw_dir/"pan-data2.xlsx",read_only=True,data_only=True)
    data=iter(wb.active.values); headers=next(data)
    cols=[headers.index(n) for n in ("Sample Set","Sample Type","Years Before Diagnosis","LR Score","LR Call")]
    groups={}; change=[]
    for row in data:
        split,typ,y,s,c=(row[i] for i in cols)
        if split not in ("Leave-In","Leave-Out") or typ not in ph["group_order"]:continue
        assert (s>=ph["supplementary_note_1_cutoff"])==(c=="Cancer")
        groups.setdefault((split,typ),[]).append((s,c,y))
        if ph["supplementary_note_1_cutoff"]<=s<ph["method_cutoff"]:
            change.append((split,typ,s,c))
    assert sorted(change)==[("Leave-Out","Post-Diagnosis",s,"Cancer") for s in old]
    for splitrow in (train,test):
        split=splitrow["split"]
        for i,tname in enumerate(ph["group_order"]):
            g=groups[(split,tname)]
            assert len(g)==splitrow["n"][i] and sum(c=="Cancer" for s,c,y in g)==splitrow["score_positive"][i]
            assert sum(c==("Healthy" if i==0 else "Cancer") for s,c,y in g)==splitrow["workbook_correct"][i]
        ys=Counter((y,c) for s,c,y in groups[(split,"Pre-Diagnosis")])
        assert [ys[i,"Cancer"]+ys[i,"Healthy"] for i in range(1,5)]==ph["prediagnosis_year_bucket"][split]["n"]
        assert [ys[i,"Cancer"] for i in range(1,5)]==ph["prediagnosis_year_bucket"][split]["positive"]
    tables=rows_docx(args.raw_dir/"thun-mmc4.docx")[1]
    assert len(tables)==6
    for i,row in enumerate(tables[2][-6:]):
        pairs=[tuple(map(int,re.match(r"(\d+)/(\d+)",v).groups())) for v in row if re.match(r"\d+/\d+",v)]
        assert [tuple(a) for mod in th["s3_stage_detected"] for a in zip(mod[i],d[i])]==pairs
    s4=tables[3]
    for rawrow,group in [(s4[3],th["s4_specificity_by_sex"]),(s4[4],th["s4_sex_positive_ovary_omitted"]),(s4[10],th["s4_age_ovary_detected"])]:
        vals=[list(map(int,v)) for v in re.findall(r"\((\d+)/(\d+)\)","|".join(rawrow))]
        if rawrow is s4[10]: assert vals==[x for g in group for x in g]
        else: assert vals[2:4]+vals[6:8]==[x for g in group for x in g]
    out["raw_checks"]=raw_checks
    out["raw_structured_checks"]={"panseer_public_Supp_Data_2_groups":len(groups),"panseer_public_Supp_Data_2_scores":sum(map(len,groups.values())),
                                  "thunder_s3_manually_transcribed_cells_verified":48,"thunder_s4_group_pairs_verified":12,
                                  "thunder_images":"Publisher images verified by frozen digest; numeric readings from original panes with related DOCX crosschecks."}
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
