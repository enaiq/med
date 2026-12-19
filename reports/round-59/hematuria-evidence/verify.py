#!/usr/bin/env python3
"""Recompute checks from frozen aggregate transcriptions; optionally check public originals."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from html.parser import HTMLParser
import json, re, subprocess
from math import comb, erfc, sqrt
from pathlib import Path
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

ap=ArgumentParser()
ap.add_argument("--raw-dir",type=Path)
ap.add_argument("--fetch",type=Path,help="download list marked 'core' into this directory before validation")
args=ap.parse_args()
folder=Path(__file__).resolve().parent
S=json.loads((folder/"source-values.json").read_text())
m=S["detect_parent"]
c=S["cytology"]
a=S["aua_statement_20_discussion"]
us=S["parent_imaging_rbus"]
nl=S["nicolau"]
g=S["community_screening_controls"]
def p(k,n): return 100*k/n
def match(k,n,target,digits=1):
    if n<=0: return False
    f=Fraction(str(target))
    half=Fraction(1,2*10**digits)
    return f-half<=Fraction(100*k,n)<f+half
def metric_fracs(tp,fp,fn,tn):
    return [(tp,tp+fn),(tn,tn+fp),(tp,tp+fp),(tn,tn+fn)]
def matrix_by_positive(total,predicted,printed,max_cases):
    candidates=[]
    for tp in range(1,predicted+1):
        for d in range(tp,max_cases+1):
            fp=predicted-tp; fn=d-tp; tn=total-d-fp
            if tn<0: continue
            if all(match(k,n,t) for (k,n),t in zip(metric_fracs(tp,fp,fn,tn),printed)):
                candidates.append([tp,fp,fn,tn])
    return candidates
def matrix_by_disease(total,d,printed):
    options=[]
    for tp in range(1,d+1):
        for fp in range(total-d+1):
            tn=total-d-fp
            if all(match(k,n,x) for (k,n),x in zip(metric_fracs(tp,fp,d-tp,tn),printed)):
                options.append([tp,fp,d-tp,tn])
    return options
assert m["visible"]+m["nonvisible"]==m["n"]
assert c["n"]==c["visible"]+c["nonvisible"]==sum(c[k] for k in ("inadequate","negative","atypical","suspicious"))
analyzed=c["n"]-c["inadequate"]
pred=c["atypical"]+c["suspicious"]
maximum=c["bladder"]+c["utuc"]
overall=matrix_by_positive(analyzed,pred,c["overall"][:4],maximum)
assert overall==[[20,22,26,486]]
tp,fp,fn,tn=overall[0]
assert fn==c["missed"]==sum(c["missed_site_counts"])
# For any positive numerator and target x>0, compatible denominators have n<=100*k/(x-half).
def denominators(k,target):
    hi=int(Fraction(100*k)/(Fraction(str(target))-Fraction(1,20)))
    return [n for n in range(k,hi+1) if match(k,n,target)]
missed=denominators(fn,c["missed_printed_pct"])
assert not missed
split_predictive={}
for key,count in [("suspicious_only",c["suspicious"]),("atypical_only",c["atypical"])]:
    f=c[key]
    split_predictive[key]={
        "tp_from_ppv":[x for x in range(count+1) if match(x,count,f[2])],
        "reported_sensitivity":f[0]}
    [num]=split_predictive[key]["tp_from_ppv"]
    split_predictive[key]["possible_disease_denominators"]=denominators(num,f[0])
assert split_predictive["atypical_only"]["possible_disease_denominators"]==[67]
assert c["atypical_only"][3]==c["suspicious_only"][3]
assert a["parent_printed_nv_v"]==[round(p(c[k],c["n"]),1) for k in ("nonvisible","visible")]
assert a["positive_atypical_printed"]==c["high_risk"]
hi=matrix_by_positive(analyzed,pred,c["high_risk"][:4],maximum)
assert hi==[[15,27,11,501]]
assert c["flow"]["with_adequate_visible"]+c["flow"]["with_adequate_nonvisible"]==analyzed
assert c["flow"]["diagram_enrolled"]-c["flow"]["withdrawn"]==m["n"]
assert c["flow"]["withdrawal_choice"]+c["flow"]["lack_cystoscopy_or_imaging"]==c["flow"]["withdrawn"]
def two_by_two(x,n,y,m):
    k=x+y
    denominator=comb(n+m,n)
    obs=comb(k,x)*comb(n+m-k,n-x)
    exact=sum(w for i in range(max(0,n+k-(n+m)),min(k,n)+1)
              if (w:=comb(k,i)*comb(n+m-k,n-i))<=obs)/denominator
    stat=(n+m)*(x*m-y*n)**2/(n*m*k*(n+m-k))
    corrected=(n+m)*max(0,abs(x*m-y*n)-(n+m)/2)**2/(n*m*k*(n+m-k))
    return {"counts_cases":[x,n,y,m],"Fisher_two_sided":exact,"Pearson_p":erfc(sqrt(stat/2)),
            "Yates_p":erfc(sqrt(corrected/2))}
assert c["ctu_combined_text"]==[c["ctu_combined_visible"][0],c["ctu_combined_all"][1]]
assert c["rbus_combined_text"]==c["rbus_combined_all"]
checks={}
for disease in ("renal","utuc"):
    got=matrix_by_disease(us["n"],us[disease+"_cases"],us[disease+"_published_pct_and_auc"][:4])
    assert len(got)==1
    fr=metric_fracs(*got[0])
    au=(fr[0][0]/fr[0][1]+fr[1][0]/fr[1][1])/2
    assert round(au,3)==us[disease+"_published_pct_and_auc"][4]
    checks[disease]={"matrix":got[0],"rates_pct":[p(k,n) for k,n in fr],"single_binary_threshold_auc":au}
assert nl["atmost5_ceus_pos"]+nl["over5_ceus_pos"]==nl["ceus_lesion_pos"]
assert nl["atmost5_n"]+nl["over5_n"]==nl["lesions"]
checks.update({
 "cytology_valid_n":analyzed, "cytology_any_positive_n":pred, "cytology_truth_upper_bound_n":maximum,
 "cytology_highrisk_matrix_tp_fp_fn_tn":hi[0], "cytology_flow_original_boxes":c["flow"],
 "cytology_all_matrix_tp_fp_fn_tn":overall[0], "cytology_all_rates_pct":[p(k,n) for k,n in metric_fracs(*overall[0])],
 "missed_no_integer_denominator":missed, "missed_pct_given_overall_matrix":p(fn,tp+fn),
 "missed_adjacent_integer_denominator_pct":{"49":p(fn,49),"50":p(fn,50)},
 "split_cytology":split_predictive, "atypical_pct_lower_given_table1":p(4,maximum),
 "combined_ppv_vs_split_ppv_implied_tp":[tp,13+4],
 "cytology_share_pct":p(c["n"],m["n"]),
 "parent_nv_v_pct":[p(m[k],m["n"]) for k in ("nonvisible","visible")],
 "nested_nv_v_pct":[p(c[k],c["n"]) for k in ("nonvisible","visible")],
 "detect_parent_site_rates_pct":{k:p(m[k],m[k.split("_",1)[1]]) for k in m if k.startswith(("bladder_","renal_","utuc_"))},
 "nv_utuc_count_and_binomial_one_sided_95pct_upper":[m["utuc_nonvisible"],m["nonvisible"],100*(1-.05**(1/m["nonvisible"]))],
 "aua_highrisk_vs_joint_all":[c["high_risk"],c["overall"]],
 "ctu_all_visible_text":[c["ctu_combined_all"],c["ctu_combined_visible"],c["ctu_combined_text"]],
 "rbus_all_visible_text":[c["rbus_combined_all"],c["rbus_combined_visible"],c["rbus_combined_text"]],
 "nicolau_rates_pct":{
    "baseline_and_CE_per_lesion":[p(nl[k],nl["lesions"]) for k in ("baseline_lesion_pos","ceus_lesion_pos")],
    "baseline_and_CE_per_patient_sensitivity":[p(nl[k],nl["truth_patient_n"]) for k in ("baseline_patient_pos","ceus_patient_pos")],
    "baseline_and_CE_per_patient_accuracy":[p(nl[k],nl["n"]) for k in ("baseline_total_correct","ceus_total_correct")],
    "CE_lesion_gt5_and_le5":[p(nl["over5_ceus_pos"],nl["over5_n"]),p(nl["atmost5_ceus_pos"],nl["atmost5_n"])]},
 "mayfield_path_confirmed_among_positive_vs_examined_pct":[p(g["mayfield_path_confirmed"],g[k]) for k in ("mayfield_dipstick_pos","mayfield_verified")],
 "messing_bc_case_denominators_screened_vs_registry":[g["messing_bc_detected"],g["messing_registry_bc"]],
 "messing_full_invasion":two_by_two(g["messing_inv_screen"],g["messing_bc_detected"],g["messing_inv_registry"],g["messing_registry_bc"]),
 "messing_restricted_invasion":two_by_two(g["messing_inv_screen"],g["messing_high_grade_or_inv_screen"],g["messing_inv_registry"],g["messing_high_grade_or_inv_registry"]),
 "messing_case_bc_death":two_by_two(g["messing_bc_deaths_screen"],g["messing_bc_detected"],g["messing_bc_deaths_registry"],g["messing_registry_bc"])
})

def norm(s):
    s=s.replace("\u00a0"," ")
    for ch in ("‐","–","—","‑"): s=s.replace(ch,"-")
    return " ".join(s.split())
def tr_text(el):
    return norm(" ".join(el.itertext()))
class Visible(HTMLParser):
    def __init__(self):
        super().__init__();self.parts=[]
    def handle_data(self,d):self.parts.append(d)
def htmltxt(path):
    parser=Visible();parser.feed(path.read_text(encoding="utf-8"))
    return norm(" ".join(parser.parts))
def pdftext(path,page):
    return norm(subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),"-layout",str(path),"-"],text=True))
def need(txt,patterns,name):
    for q in patterns:
        assert norm(q).casefold() in norm(txt).casefold(), (name,q)
    return len(patterns)
def validate(raw):
    val={}
    def check(name,patterns,info=None):
        path=raw/name
        if info is None:
            if name.endswith(".xml"): info=tr_text(ET.parse(path).getroot())
            elif name.endswith(".html"): info=htmltxt(path)
            else: raise ValueError(name)
        val[name]={"anchors":need(info,patterns,name),"verified":True}
    cf=ET.parse(raw/"detectcytology.xml")
    tb=cf.find(".//table-wrap[@id='bju14459-tbl-0002']")
    tb1=cf.find(".//table-wrap[@id='bju14459-tbl-0001']")
    rows=[" | ".join(tr_text(s) for s in r) for r in tb.findall(".//tbody/tr")]
    need(tr_text(tb1),["395 (69.7)","172 (30.3)","13 (2.3)","512 (90.3)","Upper tract TCC, n (%)","8 (1.4)","39 (6.9)"],"cytology table 1")
    for pos,key in [(0,"overall"),(2,"high_risk"),(3,"suspicious_only"),(4,"atypical_only"),(5,"ctu_combined_all"),(6,"ctu_combined_visible"),(7,"rbus_combined_all"),(8,"rbus_combined_visible")]:
        cells=rows[pos].split(" | ")[-5:][:len(c[key])]
        got=[float(z.split()[0]) for z in cells]
        assert got==c[key],(key,got)
    assert "95.9 (93.9-97.4)" in rows[3] and "95.9 (93.9-97.4)" in rows[4]
    check("detectcytology.xml",["26 patients (52.3%)","21 had bladder cancers and five had UTUC","sensitivity: 92.3, specificity: 94.9","sensitivity: 66.7%, specificity: 96.7%","nine of the 40 participating hospitals","BJU-123-74-g001.jpg"][:-1])
    it=ET.parse(raw/"detectimaging.xml")
    t=tr_text(it.find(".//table-wrap[@id='tbl1']"))
    check("detectimaging.xml",["14.3 (0.9-49.4)","50.0 (3.8-96.2)","0.571","85.7 (62.1-97.5)","41.4 (24.8-59.5)","0.925"], t)
    need(tr_text(it.getroot()),["3,556 patients","2,166 patients","33 patients (2.7%)","255 (11.0%)","urine dipstick on 2 or more occasions"],"imaging body")
    check("chinaonco.html",["10.19401/j.cnki.1007-3639.2024.06.009","0.5 cm","90%以上","10.1259/bjr/43400531"])
    check("mayfield.xml",["2356 men","474 (20%)","317 agreed","reduced to 17"])
    check("messing.xml",["1575 men","n = 509 men","Two hundred fifty-eight screening participants","21 participants (8.1%)","(10%) than in unscreened men (60%; P = .002)"])
    check("nicolau.xml",["64 bladder cancers","65.62%","60.93%","94.7%","(20%)"])
    if (raw/"tan-thesis.pdf").exists():
        check("tan-thesis.pdf",["3,556","2,311","1,245","255 (11.0)","33 (2.7)"],pdftext(raw/"tan-thesis.pdf",107))
    if (raw/"detect-flow.jpg").exists():
        data=(raw/"detect-flow.jpg").read_bytes()
        assert data.startswith(b"\xff\xd8")
        h=sha256(data).hexdigest()
        assert h==json.loads((folder/"sources.json").read_text())["frozen_primary_sha256"]["detect-flow.jpg"],"source JPEG checksum"
        val["detect-flow.jpg"]={"sha256":h,"scope":"official image; original bbox labels compared visually"}
    if (raw/"aua.pdf").exists():
        snippets=["3,556 patients presenting with hematuria","30.3% MH, 69.7% GH","567 (15.9%)","57.7%, specificity 94.9%, PPV 35.7%","97.9%, with an ROC of 0.688"]
        check("aua.pdf",snippets,pdftext(raw/"aua.pdf",19))
    return val
if args.fetch:
    args.fetch.mkdir(parents=True,exist_ok=True)
    src=json.loads((folder/"sources.json").read_text())
    def get(e):
        with urlopen(Request(e["raw_url"],headers={"User-Agent":"Mozilla/5.0"}),timeout=24) as h: data=h.read()
        (args.fetch/e["file"]).write_bytes(data)
    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(get,[e for e in src["sources"] if e.get("core")]))
    args.raw_dir=args.fetch
if args.raw_dir:
    checks["raw_checks"]=validate(args.raw_dir)
print(json.dumps(checks,indent=2,ensure_ascii=False,sort_keys=True))
