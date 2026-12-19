#!/usr/bin/env python3
"""Aggregate-only reconstruction. Standard Python; pdftotext only with --raw-dir."""
import argparse, hashlib, json, math, re, subprocess, unicodedata
from itertools import chain
from pathlib import Path
from xml.etree import ElementTree as ET

P=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--raw-dir",type=Path)
args=parser.parse_args()
s=json.loads((P/"source-values.json").read_text())
sources=json.loads((P/"sources.json").read_text()) if args.raw_dir else {}
out={}
def chi(a,n,b,m):
    aa=a*(m-b)-b*(n-a)
    return (n+m)*aa**2/(n*m*(a+b)*(n+m-a-b))
def stat(a,n,b,m):
    z=chi(a,n,b,m)
    return {"percent":[100*a/n,100*b/m],"chi2":z,"p":math.erfc(math.sqrt(z/2))}
def mcn(a,b):
    d=a+b
    return min(1,2*sum(math.comb(d,j) for j in range(min(a,b)+1))/2**d)
def r3(p,q): return f"{p:.3f}"==f"{q:.3f}"
def named(rows,n):
    return stat(rows[0],n,rows[1],n)
def implies(statrow,printed):
    return r3(statrow["chi2"],printed["chi2"]) and r3(statrow["p"],printed["p"])
li=s["li_614"]; ar,low,mid=li["rows"]; na,nlo,nmi=ar["n"],low["n"],mid["n"]
byrow=[named(d["hits"],d["n"]) for d in li["rows"]]
assert [implies(i,j) for i,j in zip(byrow,li["rows"])]==[True,True,False]
assert all([round(y,1) for y in i["percent"]]==j["display_percent"] for i,j in zip(byrow,li["rows"]))
nh=[n for n in range(max(mid["hits"]),na+1) if implies(named(mid["hits"],n),mid)]
assert nh==[124]
counts=[x+y for x,y in zip(low["hits"],mid["hits"])]
h_new=nlo+nh[0]; h_print=nlo+nmi
s_new=named(counts,h_new);s_print=named(counts,h_print)
assert implies(s_new,li["body_psa_le_20"]) and [round(x,1) for x in s_new["percent"]]==li["body_psa_le_20"]["display_percent"]
nx=[n for n in range(max(counts),na+1) if implies(named(counts,n),li["body_psa_le_20"]) and [round(x,1) for x in named(counts,n)["percent"]]==li["body_psa_le_20"]["display_percent"]]
assert nx==[260]
a,b=ar["hits"]; hi=[a-counts[0],b-counts[1]]
poss=[{"union":u,"discordants":[u-b,u-a],"p":mcn(u-b,u-a)} for u in range(max(a,b),li["full_malignant_upper"]+1)]
assert max(q["p"] for q in poss)<ar["p"]
out["li_614"]={"printed_rows_recalculated":byrow,"medium_chi2_p_candidates":nh,"medium_124":named(mid["hits"],nh[0]),
               "combined":dict(hits=counts,printed_sum_n=h_print,printed_sum_stats=s_print,
               joint_repeat_candidates=nx,repeat_n=h_new,repeat_stats=s_new),
               "high_PSA":{"implied_hits":hi,"implied_n_display":na-h_print,"implied_n_alternate":na-h_new,
               "excess_over_display":[x-(na-h_print) for x in hi]},
               "paired_union_conditional":{"min":poss[0],"max":poss[-1],"p_below_0_05_union_max":max(q["union"] for q in poss if q["p"]<.05)},
               "mean_core_difference_from_total":(li["all_cores_targeted_systematic"][1]-li["all_cores_targeted_systematic"][0])/na}
g=s["goteborg_2"]
def risk(hits,den):
    vals=[x/n for x,n in zip(hits,den)]
    return dict(percent=[100*v for v in vals],ratio=vals[0]/vals[1])
out["goteborg_2"]={"screened":{k:risk(g[k],g["screened"]) for k in ("low_grade","significant")},
   "biopsied_descriptive_only":{k:risk(g[k],g["all_biopsied"]) for k in ("low_grade","significant")},
   "mri_negative_biopsied_percent":risk(g["mri_negative_biopsied"],g["mri_negative"])["percent"]}
p=s["precision"]
out["precision"]={k:risk(p[k],p["n"]) for k in ("significant","insignificant")}
m=s["mri_first"]; a,b,c=[m[k] for k in ("systematic_only","targeted_only","both")]; n=m["analyzed"]
out["mri_first"]={"systematic_targeted_joint":[a+c,b+c,a+b+c],"percent_of_all":[100*i/n for i in (a+c,b+c,a+b+c)],"only_percent_of_all":[100*a/n,100*b/n],"only_percent_of_joint":[100*a/(a+b+c),100*b/(a+b+c)],"mcnemar_exact":mcn(a,b)}
t=s["trio"]; nn=t["surgery"]
out["trio"]={"total_joint_any_percent":100*t["joint_any_positive"]/t["all"],
   "counts_implied_by_rounded_surgical_percents":[[i for i in range(nn+1) if round(100*i/nn,1)==x] for x in t["upgrade_to_gg3"]]}
p=s["promis"]; n=p["three_tests"]; fn=p["mri_false_negatives"]; tp=p["primary_cs"]-fn; tn=p["mri_negative"]-fn; fp=n-tp-fn-tn
out["promis"]={"primary_confusion_tp_fp_fn_tn":[tp,fp,fn,tn],"primary_Sen_Spe_PPV_NPV":[100*tp/(tp+fn),100*tn/(tn+fp),100*tp/(tp+fp),100*tn/(tn+fn)],
               "alternative_gg2_npv_display":p["alt_gg2_mri_npv_reported"]}
z=s["zhao_103"]; n=z["paired_n"]; a,b=z["patients_positive_syst_target"]; zz=z["pathology_pos"]
n1,a1=z["systematic_cores_total_positive"];n2,b2=z["targeted_cores_total_positive"]; n3=z["targeted_fraction_display_denom"]
tp,fp,fn,tn=z["adc_confusion_tp_fp_fn_tn"]
out["zhao_103"]={"biopsy_patients_independent":stat(a,n,b,n),"biopsy_patients_paired_if_all_66_union":{"both":a+b-zz,"only_systematic_targeted":[zz-b,zz-a],"p":mcn(zz-b,zz-a)},
                 "cores_column_218":stat(a1,n1,b2,n2),"cores_fraction_219":stat(a1,n1,b2,n3),"adc_Sen_Spe":[100*tp/(tp+fn),100*tn/(tn+fp)]}
y=s["yao_255"]
out["yao_255"]={"addition_nested_all_exact":mcn(y["all"][1]-y["all"][0],0),
                "addition_nested_significant_exact":mcn(y["significant"][1]-y["significant"][0],0),
                "third_core_nested_all_cs_exact":[mcn(i,0) for i in y["additional_third_core_all_cs"]]}
def compact(text):
    s=unicodedata.normalize("NFKC",text)
    return re.sub(r"\s+", "",s.replace("\u00ad","").replace("·","."))
class VisibleHTML(__import__("html.parser",fromlist=["HTMLParser"]).HTMLParser):
    def __init__(self): super().__init__(); self.chunks=[]
    def handle_data(self,data): self.chunks.append(data)
def source_text(entry,path):
    if entry["format"]=="pdf":
        return subprocess.check_output(["pdftotext","-layout",str(path),"-"],text=True)
    if entry["format"]=="xml":
        root=ET.parse(path).getroot()
        return " ".join(root.itertext())
    t=path.read_text()
    # SSR HTML can contain public bibliographic references inside JSON escapes.
    t=re.sub(r"\\u([0-9A-Fa-f]{4})",lambda m:chr(int(m[1],16)),t)
    h=VisibleHTML();h.feed(t)
    return " ".join(h.chunks)+"\n"+t
if args.raw_dir:
    raw_checks={}; all_misses={}
    for entry in sources["machine_inputs"]:
        path=args.raw_dir/entry["file"]
        b=path.read_bytes()
        got=compact(source_text(entry,path))
        misses=[x for x in entry["anchors"] if compact(x) not in got]
        if misses: all_misses[entry["file"]]=misses
        raw_checks[entry["file"]]={"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"anchors":len(entry["anchors"]),
                             "frozen_file_sha256_match":hashlib.sha256(b).hexdigest()==entry["sha256"]}
    assert not all_misses, all_misses
    out["raw_checks"]=raw_checks
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
