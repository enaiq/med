#!/usr/bin/env python3
"""Recheck published vascular-diagnostic aggregates offline."""
import json
from fractions import Fraction as F
from math import comb,erfc,sqrt
from pathlib import Path
d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
s=d["she_2024"]; w=d["wang_2024"]
def fl(x): return round(float(x),10)
def box(mid,places):
    h=F(1,2*10**places); m=F(str(mid))
    return m-h,m+h
def prop_hits(n,v,places,percent=True):
    lo,hi=box(v,places)
    scale=100 if percent else 1
    return [k for k in range(n+1) if lo*n<=scale*k<=hi*n]
def ok(v,mid,places):
    lo,hi=box(mid,places)
    return lo<=v<=hi
def rates(tp,fp,fn,tn):
    p=tp+fn; q=tn+fp; a=tp+fp; b=tn+fn; n=p+q
    pe=F(p*a+q*b,n*n)
    po=F(tp+tn,n)
    return [100*po,F(100*tp,p),F(100*tn,q),F(100*tp,a),F(100*tn,b),(po-pe)/(1-pe)]
def margins(tab):
    tp,fp,fn,tn=tab
    return {"reference_positive_negative":[tp+fn,fp+tn],"imaging_positive_negative":[tp+fp,fn+tn],"n":sum(tab)}
pools={}
cap=sum(w["reference_vessels"].values())
for source,r in w["printed"].items():
    pp=[(n,tp) for n in range(1,cap) for tp in prop_hits(n,r[1],2)]
    qq=[(n,tn) for n in range(1,cap) for tn in prop_hits(n,r[2],2)]
    out=[]
    for p,tp in pp:
        for q,tn in qq:
            if p+q>cap: break
            fp=q-tn; fn=p-tp
            if min(tp+fp,fn+tn)==0: continue
            tab=[tp,fp,fn,tn]
            r1=rates(*tab)
            if all(ok(a,b,3 if i==5 else 2) for i,(a,b) in enumerate(zip(r1,r))):
                out.append({"tp_fp_fn_tn":tab,"margins":margins(tab),"rates_and_kappa":list(map(fl,r1))})
    pools[source]=out
assert [x["margins"]["n"] for x in pools["all"]]==[342]
assert [x["margins"]["n"] for x in pools["artery"]]==[228]
assert [x["margins"]["n"] for x in pools["vein"]]==[114,228,342]
component=[(a["tp_fp_fn_tn"],v["tp_fp_fn_tn"]) for a in pools["artery"] for v in pools["vein"] if a["margins"]["n"]+v["margins"]["n"]==cap]
assert component==[([189,3,7,29],[77,3,12,22])]
alltab=pools["all"][0]["tp_fp_fn_tn"]
com=[sum(pair) for pair in zip(*component[0])]
assert margins(com)==margins(alltab)
diff=[a-b for a,b in zip(alltab,com)]
assert diff==[1,-1,-1,1]

m=s["venue"]["MRI"]["artery"]; c=s["venue"]["CT"]["artery"]
n=m[1]+m[3]
assert n==c[1]+c[3]==317
f1,f2=m[1],c[1]
ppairs=[]
for com_fp in range(max(0,f1+f2-n),min(f1,f2)+1):
    mo,co=f1-com_fp,f2-com_fp
    p=min(F(1),F(2*sum(comb(mo+co,k) for k in range(min(mo,co)+1)),2**(mo+co)))
    ppairs.append((mo,co,p))
L,H=min(a[-1] for a in ppairs), max(a[-1] for a in ppairs)
assert L==F(1,2) and H==F(93,128)
# Independent two-sample Pearson, purely as a contrast.
x,y,z,q=m[3],m[1],c[3],c[1]
chisq=F((x+y+z+q)*(x*q-y*z)**2,(x+y)*(z+q)*(x+z)*(y+q))
auc_checks={}
for model,by_type in s["table4"].items():
    auc_checks[model]={}
    for vessel,(se,sp,auc) in by_type.items():
        piv=s["venue"]["MRI"][vessel]
        pv, nv = piv[0]+piv[2],piv[1]+piv[3]
        tps=prop_hits(pv,se,3,False); tns=prop_hits(nv,sp,3,False)
        assert len(tps)==len(tns)==1
        tp,tn=tps[0],tns[0]
        tab=[tp,nv-tn,pv-tp,tn]
        if model!="combined": assert tab==s["venue"][model][vessel]
        ba=(F(tp,pv)+F(tn,nv))/2
        assert ok(ba,auc,3)
        auc_checks[model][vessel]={"reference_positive_negative":[pv,nv],"tp_fp_fn_tn":tab,
          "published_auc":auc,"binary_score_auc_equals_balanced_accuracy":fl(ba),"three_decimal_match":True}
old=d["lu_1997_historical"]
cut=old["high_group_starting_grade"]
vg=old["vessels_by_grades_0_to_4"]; ug=old["unresectable_by_grades_0_to_4"]
tp=sum(ug[cut:]); fp=sum(vg[cut:])-tp; fn=sum(ug[:cut]); tn=sum(vg[:cut])-fn
hist=[tp,fp,fn,tn]
rr=rates(*hist)
assert hist==[21,1,4,54] and all(ok(a,b,0) for a,b in zip(rr[1:5],old["reported_sensitivity_specificity_ppv_npv_pct"]))
out={
 "wang_2024":{
   "all_candidates_for_each_row_up_to_total_vessels":pools,
   "two_disjoint_groups_exhausting_342_unique_artery_and_vein":component[0],
   "summed_artery_and_vein_tp_fp_fn_tn":com,
   "printed_whole_minus_component_sum_tp_fp_fn_tn":diff,
   "component_sum_rates_and_kappa":list(map(fl,rates(*com))),
   "difference_in_agreements":alltab[0]+alltab[3]-com[0]-com[3]
 },
 "she_2024":{
   "arterial_specificity_mri_ct_pct":[fl(F(100*m[3],n)),fl(F(100*c[3],n))],
   "arterial_specificity_paired_two_sided_exact_p_min_max":[fl(L),fl(H)],
   "arterial_specificity_discordants_mri_only_false_positive_ct_only_false_positive_and_p":[[a,b,fl(p)] for a,b,p in ppairs],
   "arterial_specificity_independent_pearson_chi2_and_p":[fl(chisq),fl(erfc(sqrt(float(chisq)/2)))],
   "table4_binary_workpoint_auc_controls":auc_checks
 },
 "lu_1997_historical_unresectability_of_vessels":{
   "tp_fp_fn_tn":hist,"recomputed_sensitivity_specificity_ppv_npv_pct":list(map(fl,rr[1:5]))
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
