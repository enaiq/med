#!/usr/bin/env python3
"""Recalculate aggregate counts; optional source anchors from reproducible public bytes."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from pathlib import Path
from xml.etree import ElementTree as ET

P=Path(__file__).resolve().parent
pa=argparse.ArgumentParser(description=__doc__);pa.add_argument("--raw-dir",type=Path);args=pa.parse_args()
s=json.loads((P/"source-values.json").read_text())
def pct(k,n):return 100*k/n
def candidates(n,a):return [k for k in range(n+1) if abs(pct(k,n)-a)<.05-1e-10]
def odds_wald(k,n,l,m):
    missing=[n-k,m-l]
    x=k*(m-l)/(l*(n-k));e=math.sqrt(1/k+1/(n-k)+1/l+1/(m-l));z=math.log(x)/e
    return {"or":x,"logwald_95":[math.exp(math.log(x)-1.95996398454*e),math.exp(math.log(x)+1.95996398454*e)],
            "p_wald":math.erfc(abs(z)/math.sqrt(2))}
g=s["guangzhou"];out={}
stage_overall=candidates(g["baseline_cancers"],g["text_stage_i_percent"])
assert stage_overall==[165]
G={}
for part in g["groups"]:
    hits=part["cancer_baseline"];N=part["n"];more=part["cancer_baseline_interval"]
    assert sum(hits)==200 and sum(more)==207
    choices=[candidates(n,x) for n,x in zip(hits,part["printed_stage_i_percent"])]
    assert all(len(x)==1 for x in choices)
    vals=[x[0] for x in choices]
    ais=[x-y for x,y in zip(hits,part["excluding_ais"])]
    mia=[x-y for x,y in zip(part["excluding_ais"],part["excluding_ais_mia"])]
    assert sum(ais)==7 and sum(mia)==43 and sum(vals)==172
    G[part["label"]]={"case_rates_baseline_high_low":[pct(a,b) for a,b in zip(hits,N)],"not_selected_percent_of_baseline":pct(hits[1],sum(hits)),
        "not_selected_percent_with_interval":pct(more[1],sum(more)),"stage_printed_integer_counts":vals,"stage_printed_integer_total":sum(vals),
        "ais_counts":ais,"mia_counts":mia,"compatible_stage_i_counts_excluding_ais":[x-y for x,y in zip(vals,ais)]}
assert all(sum(x["compatible_stage_i_counts_excluding_ais"])==stage_overall[0] for x in G.values())
n=g["baseline_n"];pos=g["baseline_positive_ldct"];tp=g["baseline_cancers"];fn=g["interval_cancers"];fp=pos-tp;tn=n-tp-fn-fp
out["guangzhou"]={"stage_I_from_overall":stage_overall,"risk_group_reconstructions":G,"diagnostic_confusion_tp_fp_fn_tn":[tp,fp,fn,tn],
   "diag_sens_spec_ppv_npv":[pct(tp,tp+fn),pct(tn,tn+fp),pct(tp,tp+fp),pct(tn,tn+fn)],
   "elcc_diagnosis_percent":[pct(*x) for x in g["elcc"]],"elcc_mortality_and_conditional_OS":[g["elcc_observational_lung_mortality_hr"],g["elcc_in_diagnosed_os_hr"]]}

t=s["talent"]; F=t["final_family"]; n=t["n"]; N=t["firstyear_cancers"]; p=t["baseline_positive_ldct"]
old_family_num=t["development_family_LDCT_positive_cases"];old_total=t["development_snapshot_cancers"];old_family_den=F["history"][1]
old_family_cases=[x for x in range(old_family_num,old_total+1) if abs(pct(old_family_num,x)-t["development_family_sensitivity"])<.05]
assert old_family_cases==[192]
assert old_total-(old_family_cases[0])==121
assert F["history"][0]+F["other_factors_only"][0]==N
assert t["firstyear_invasive"]+t["firstyear_ais"]==N
assert t["development_snapshot_invasive"]+t["development_snapshot_ais"]==old_total
assert sum(a[0] for a in t["recorded_sex"])==N
assert sum(a[1] for a in t["recorded_sex"])==n
p1=candidates(N,t["abstr_display_metrics"][0]);assert p1==[293]
tp=p1[0];fp=p-tp;fn=N-tp;tn=n-tp-fp-fn
tab=[pct(tp,tp+fn),pct(tn,tn+fp),pct(tp,tp+fp),pct(tn,tn+fn)]
assert [round(a,1) for a in tab]==t["abstr_display_metrics"]
o=odds_wald(*F["history"],*F["other_factors_only"])
assert [round(v,2) for v in o["logwald_95"]]==F["printed_unadjusted_or"][1:]
out["talent"]={
    "initial_and_final":[{"n":n,"all":[old_total,pct(old_total,n)],"invasive":t["development_snapshot_invasive"],"ais":t["development_snapshot_ais"],
      "family_yes_risk":pct(old_family_cases[0],old_family_den),"family_no_risk":pct(old_total-old_family_cases[0],F["other_factors_only"][1])},
     {"n":n,"all":[N,pct(N,n)],"invasive":t["firstyear_invasive"],"ais":t["firstyear_ais"],"family_yes_risk":pct(*F["history"]),"family_no_risk":pct(*F["other_factors_only"])}],
    "study_never_smokers_n_pct":[t["never_smokers"],pct(t["never_smokers"],n)],
    "others_n_pct":[n-t["never_smokers"],pct(n-t["never_smokers"],n)],
    "diagnostic_confusion_tp_fp_fn_tn":[tp,fp,fn,tn],"diag_sens_spec_ppv_npv":tab,
    "stage_i_pct":pct(t["firstyear_stage_i"],N),"stage_0_i_assuming_AIS_0_pct":pct(t["firstyear_stage_i"]+t["firstyear_ais"],N),
    "family_unadjusted":o,"sex_unadjusted_positive_control":odds_wald(*t["recorded_sex"][0],*t["recorded_sex"][1]),
    "sex_percent":[pct(*a) for a in t["recorded_sex"]]
}
ns=s["nelson"]; nl=s["nlst"]
assert sum(k for k,n in ns["figures"])==ns["cumulative"][0]
assert ns["paragraph"][0][:2]==ns["paragraph"][2][:2]
assert [round(pct(k,n),1)==v for k,n,v in ns["paragraph"]]==[False,True,True]
out["western_comparators"]={
    "nelson_round_figure_percent":[pct(*x) for x in ns["figures"]],"nelson_round_paragraph_count_pair_percent":[pct(k,n) for k,n,r in ns["paragraph"]],
    "nelson_round_cycle_number_needed_to_screen":[n/k for k,n in ns["figures"]],
    "nelson_cumulative_percent":pct(*ns["cumulative"]),
    "nlst_all_ascertained_percent_of_assigned":pct(nl["first_period_ct_all_diagnoses"],nl["ct_random_assigned_first_period"]),
    "nlst_positive_CT_diagnoses_percent_of_screened":pct(nl["first_period_ct_screen_positive_diagnoses"],nl["ct_screened_first_period"])
}

def compact(x):
    x=unicodedata.normalize("NFKC",x).replace("\u00ad","").replace("·",".").replace("–","-").replace("−","-")
    return re.sub(r"\s+","",x).lower()
def raw(path,f):
    if f=="pdf": return subprocess.check_output(["pdftotext","-layout",str(path),"-"],text=True)
    if f=="xml": return " ".join(ET.parse(path).getroot().itertext())
    x=path.read_text()
    if f=="json": return json.dumps(json.loads(x),ensure_ascii=False)
    if f=="html":
        from html.parser import HTMLParser
        import html
        class Text(HTMLParser):
            def __init__(self):super().__init__();self.s=[]
            def handle_data(self,d):self.s.append(d)
        x=html.unescape(re.sub(r"\\u([0-9A-Fa-f]{4})",lambda m:chr(int(m[1],16)),x))
        h=Text();h.feed(x);return " ".join(h.s)+" "+x
    return x
if args.raw_dir:
    R=args.raw_dir; m=json.loads((P/"sources.json").read_text())
    validated={}; misses={}
    for v in m["machine_inputs"]:
        p=R/v["file"]; b=p.read_bytes(); h=hashlib.sha256(b).hexdigest()
        w=compact(raw(p,v["format"])); err=[a for a in v["anchors"] if compact(a) not in w]
        if err:misses[p.name]=err
        validated[p.name]={"bytes":len(b),"anchors":len(v["anchors"]),"sha256":h,"frozen_file_sha256_match":h==v["sha256"]}
    assert not misses,misses
    # Directly cross-check the actual HTML table fractions against the independently transcribed anchors.
    from html.parser import HTMLParser
    class Tabs(HTMLParser):
        def __init__(self):
            super().__init__();self.x=[];self.t=None;self.r=None;self.c=None
        def handle_starttag(self,tag,attrs):
            if tag=="table":self.t=[]
            if self.t is None:return
            if tag=="tr":self.r=[]
            if tag in ("td","th"):self.c=[]
        def handle_data(self,d):
            if self.c is not None:self.c.append(d)
        def handle_endtag(self,tag):
            if tag in ("td","th") and self.c is not None and self.r is not None:self.r.append(" ".join(" ".join(self.c).split()));self.c=None
            if tag=="tr" and self.r is not None:self.t.append(self.r);self.r=None
            if tag=="table" and self.t is not None:self.x.append(self.t);self.t=None
    j=Tabs();j.feed((R/"jama-minimal.html").read_text()); tab=j.x[1]
    def fraction(row,col):
        k,n=re.search(r"\((\d+) of ([\d ]+)\)",tab[row][col]).groups()
        return int(k),int(n.replace(" ",""))
    assert fraction(1,1)==(200,11708) and fraction(1,2)==(200,207) and fraction(1,3)==(9456,11501)
    for part,(hi,lo) in zip(g["groups"],((3,7),(11,15))):
        for use_idx,row in enumerate((hi,lo)):
            assert fraction(row,1)==(part["cancer_baseline"][use_idx],part["n"][use_idx])
            assert fraction(row,2)==(part["cancer_baseline"][use_idx],part["cancer_baseline_interval"][use_idx])
            assert fraction(row+1,1)[0]==part["excluding_ais"][use_idx]
            assert fraction(row+2,1)[0]==part["excluding_ais_mia"][use_idx]
    out["raw_checks"]=validated
    out["raw_structure_checks"]={"JAMA_table_2_cells_verified":19}
print(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
