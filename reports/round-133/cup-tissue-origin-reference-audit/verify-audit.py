#!/usr/bin/env python3
"""Reproduce journal-level aggregate numerators and metric types; no network."""
import json
from pathlib import Path
from fractions import Fraction as Q
from math import erfc, sqrt,exp

x=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
s=x["Sun2022"]; c=x["comparators"]
n=s["evaluable"]; y=s["agreement"]; b=s["enrolled"]
assert b-sum(s["qc_excluded"])==n==s["primary"]+s["metastatic"]
assert sum(z["n"] for z in s["strata"])==sum(z["pred"] for z in s["strata"])==n
assert sum(z["tp"] for z in s["strata"])==y
assert sum(z[0] for z in [s["retrospective"],s["prospective"]])==y
classes={}
nmatch=0
for z in s["strata"]:
    p=z["n"]; tp=z["tp"]; fp=z["pred"]-tp; fn=p-tp; tn=n-p-fp
    ratios=[Q(tp,p),Q(tn,tn+fp),Q(tp,tp+fp),Q(tn,tn+fn)]
    flags=[abs(100*v-Q(r))<Q(1,20) for v,r in zip(ratios,z["rates"])]
    nmatch+=sum(flags)
    classes[z["name"]]={"TP":tp,"FP":fp,"TN":tn,"FN":fn, "Se_Sp_PPV_NPV":[float(v) for v in ratios],
                        "matches_published_4_rates":flags}
assert nmatch==84
def yates(a,b):
    tp, md=a; rp, nd=b
    ta,fp,tn,fn=tp,md-tp,nd-rp,rp
    N=md+nd
    chi=N*max(Q(0),abs(ta*tn-fp*fn)-Q(N,2))**2/(md*nd*(ta+fn)*(tn+fp))
    return {"chi_square":float(chi),"P_df1":erfc(sqrt(float(chi)/2))}
qsum=sum(t for t,_ in s["centers"])
frac=Q(qsum,n)
cp=sum((t-m*frac)**2/(m*frac*(1-frac)) for t,m in s["centers"])
z=c["Ye2020"]
e=c["Hainsworth_prospective"]
w= c["Zhang2021"]
u=c["r50_Varadhachary"]; v=c["r51_van_Laar"]; m=c["r53_Monzon"]; h=c["r54_Hainsworth"]
f=c["r52_Pillai"]
urol=s["urothelial"]
out={"Sun_2022":{"QC_excluded_n":b-n,"analytical_success":n/b,"agreement_evaluable":y/n,
    "observed_results_confirmed_all_attempts":y/b,"retrospective":s["retrospective"][0]/s["retrospective"][1],
    "prospective":s["prospective"][0]/s["prospective"][1],
    "prospective_vs_retrospective_yates":yates(s["retrospective"],s["prospective"]),
    "histologic_grade_yates":yates(*s["grades"]),"center_chi_square":float(cp),"center_P_df2":exp(-float(cp)/2),
    "known_metastatic_agreement_bounds_from_pool_only":[max(0,y-s["primary"])/s["metastatic"],min(y,s["metastatic"])/s["metastatic"]],
    "urothelial_table3_recalc_pct":100*urol["correct"]/urol["n"],"urothelial_table3_printed_pct":urol["printed_pct"],
    "actual_matrix_fully_reproduced_tab2_fraction_count":nmatch,
    "classes":classes,
    "head_neck_to_gastroesophagus_share_of_gastro_FP":s["head_neck_to_gastroesophagus"]/classes["Gastroesophagus"]["FP"]},
    "separate_source_metrics":{"Varadhachary_assignments_among_successes":u["assigned"]/u["successful"],
    "Varadhachary_assignments_among_enrolled":u["assigned"]/u["enrolled"],
    "van_Laar_supports_clinical_suspicion":v["clinical_support"]/v["published_CUP"],
    "Pillai_known_source_agreement":f["agreement"]/f["known_tissue"],
    "Monzon_unique_CUP_calls":m["unique_call"]/m["CUP"],
    "Hainsworth_CRC_selected_above_probability_threshold":h["selected_colorectal"]/h["assayed"],
    "Hainsworth_CUP_prospective_assignments_among_successes":e["assigned"]/e["successful"],
    "Hainsworth_CUP_prospective_assignments_among_enrolled":e["assigned"]/e["enrolled"],
    "Ye_known_source":(z["known_primary_correct"]+z["known_metastatic_correct"])/(z["known_primary_n"]+z["known_metastatic_n"]),
    "Ye_CUP_clinical_compatibility":z["clinical_compatible"]/z["CUP"],
    "Zhang_CUP_clinical_reference_agreement":w["clinical_agreement"]/w["CUP"]}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
