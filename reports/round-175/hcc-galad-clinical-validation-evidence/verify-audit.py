#!/usr/bin/env python3
"""Replicate clinical aggregate table checks offline."""
import json
from itertools import product
from fractions import Fraction as F
from pathlib import Path
i=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
w=i["wei_2025"]; c=i["chen_2022"]; h=i["huang_2022_cited_reference32"]
rows=w["rows"]

def r(x,n=10):
    return round(float(x),n)
def pct(x,n):
    return F(100*x,n)
def hits(n,v,d=2):
    mid=F(str(v))
    tol=F(1,2*10**d)
    return [k for k in range(n+1) if (mid-tol)*n<=100*k<(mid+tol)*n]
def match(value, v, d=2):
    f=F(str(v)); tol=F(1,2*10**d)
    return f-tol<=value<f+tol
def box(v):
    f=F(str(v))/100
    e=F(1,20000)
    return [max(F(0),f-e),min(F(1),f+e)]
def inverse(s,t,value,kind):
    if kind=="PPV":
        num=value*(1-t)
        den=num+(1-value)*s
    else:
        num=t*(1-value)
        den=num+value*(1-s)
    return num/den
def inverse_ranges(se,sp,ppv,npv):
    if max(se,sp,ppv,npv)>=100 or min(se,sp,ppv,npv)<=0:
        return None
    pp=[inverse(s,t,v,"PPV") for s,t,v in product(box(se),box(sp),box(ppv))]
    nn=[inverse(s,t,v,"NPV") for s,t,v in product(box(se),box(sp),box(npv))]
    return (min(pp),max(pp)),(min(nn),max(nn))

detail={}
nclosed=match_p=match_n=ndis=ncross=npv_lower=ppv_prevalence_lower=literal_note_unique=0
unclosed=[]
for kind,group in rows.items():
    n,p=group["n_negative"],group["n_positive"]
    detail[kind]={}
    for tab in group["methods"]:
        name,auc,score,se,sp,ppv,npv,youd,ptext=tab
        aa=hits(p,se); bb=hits(n,sp)
        literal_note_unique+=len(aa)==len(hits(n-p,sp))==1
        rate={"positive_n":p,"negative_n":n,"sensitivity_allowed_tp":aa,"specificity_allowed_tn":bb}
        if len(aa)==len(bb)==1:
            nclosed+=1
            tp,tn=aa[0],bb[0]
            fp,fn=n-tn,p-tp
            pp,nn=pct(tp,tp+fp),pct(tn,tn+fn)
            mc,mn=match(pp,ppv),match(nn,npv)
            match_p+=mc
            match_n+=mn
            npv_lower+=F(str(npv))<nn
            rate.update({"tp_fp_fn_tn":[tp,fp,fn,tn],"ppv_calculated_pct":r(pp),"npv_calculated_pct":r(nn),
                         "ppv_two_decimals_match":mc,"npv_two_decimals_match":mn,"fpr_pct":r(pct(fp,n))})
        else:
            unclosed.append([kind,name])
        b=inverse_ranges(se,sp,ppv,npv)
        if b is not None:
            ncross+=1
            y,z=b
            empty=min(y[1],z[1])<max(y[0],z[0])
            ndis+=empty
            ppv_prevalence_lower+=y[1]<z[0]
            rate.update({"ppv_implied_prevalence_interval_pct":[r(100*t) for t in y],
                         "npv_implied_prevalence_interval_pct":[r(100*t) for t in z],
                         "no_common_standardized_prevalence_with_rounding_slack":empty})
        detail[kind][name]=rate

assert len(unclosed)==3 and nclosed==27 and match_p==2 and match_n==0 and npv_lower==27 and literal_note_unique==1 and ndis==ncross==ppv_prevalence_lower==29

def get(kind,name):
    return next(x for x in rows[kind]["methods"] if x[0]==name)
def diag(kind,name):
    return detail[kind][name]["tp_fp_fn_tn"]
frow=get("T5_validation","GP73"); lr=get("T6_afp_low_validation","GP73")
cols=w["column_order"]
repeated=[k for k in ["cutoff","sensitivity_pct","specificity_pct","Youden"] if frow[cols.index(k)]==lr[cols.index(k)]]
assert len(repeated)==4
p5=diag("T5_derivation","G-GADA")
p7=diag("T7_cirrhosis_derivation","G-GADA")
assert get("T5_derivation","G-GADA")[2]==get("T7_cirrhosis_derivation","G-GADA")[2]
assert p5[0]==p7[0] and p5[2]==p7[2]
other = [p5[j]-p7[j] for j in range(4)]
assert other==[0,17,0,105]

dtest=diag("T5_validation","G-GADA")
ctest=diag("T7_cirrhosis_validation","G-GADA")
tp_bounds=[ctest[0],dtest[0]]
fp_bounds=[0,dtest[1]]
n_cases=rows["T5_validation"]["n_positive"]
n_cont=rows["T5_validation"]["n_negative"]
score_path=[get(k,"G-GADA")[2] for k in ["T5_validation","T5_derivation","T7_cirrhosis_validation"]]
assert score_path[0]<score_path[1]<score_path[2] and rows["T5_validation"]["n_positive"]==rows["T7_cirrhosis_validation"]["n_positive"]
fpr_comp=[r(pct(t[1],t[1]+t[3])) for t in (p5,p7,other)]
out={
 "wei_2025_table_audit":{
  "rows_without_same_nominal_integer_se_sp":[x for x in unclosed],
  "rows_with_unique_integer_tp_tn":nclosed,
  "rows_with_unique_integer_tp_tn_using_literal_total_over_positive_note":literal_note_unique,"ppv_matches_in_unique_rows":match_p,"npv_matches_in_unique_rows":match_n,
  "printed_npv_below_recomputed_in_unique_rows":npv_lower,
  "ppv_implied_prevalence_strictly_below_npv_interval":ppv_prevalence_lower,
  "nondegenerate_rows_in_bayes_check":ncross,"disjoint_PPv_NPv_prevalence_intervals_among_nondegenerate_rows":ndis,
  "table6_gp73_low_afp_repeated_t5_all_validation_fields":repeated,"detail":detail,
  "validation_workpoint_cutoffs_derivation_then_validation":{m:[[get("T"+t+"_derivation" if t=="5" else "T"+t+"_afp_low_derivation" if t=="6" else "T"+t+"_cirrhosis_derivation",m)[2],
   get("T"+t+"_validation" if t=="5" else "T"+t+"_afp_low_validation" if t=="6" else "T"+t+"_cirrhosis_validation",m)[2]] for t in ["5","6","7"]] for m in ["G-GADA","GALAD"]},
  "derivation_same_threshold_each_group":{
     "all_tp_fp_fn_tn":p5,"cirrhosis_comparison_tp_fp_fn_tn":p7,"remaining_controls_fp_tn":[other[1],other[3]],
     "ordinary_fpr_all_cirrhosis_other_pct":fpr_comp,
     "prevalence_all_cirrhosis_comparison_pct":[r(pct(t[0]+t[2],sum(t))) for t in (p5,p7)],
     "ordinary_ppv_all_cirrhosis_comparison_pct":[r(pct(t[0],t[0]+t[1])) for t in (p5,p7)]},
  "fixed_0_21_score_validation_bounds_conditional_on_shared_scores_and_cases":{
     "score_threshold_low_mid_high":score_path,"tp_bounds":tp_bounds,"fp_bounds":fp_bounds,
     "sensitivity_pct_range":[r(pct(t,n_cases)) for t in tp_bounds],
     "specificity_pct_range":[r(pct(n_cont-t,n_cont)) for t in reversed(fp_bounds)]}
 },
 "chen_2022":{
   "total_recomputed_from_abstract_groups":sum(c["abstract_training"].values())+sum(c["testing"].values()),
   "total_recomputed_from_methods_groups":sum(c["methods_training"].values())+sum(c["testing"].values()),
   "single_new_control_can_at_most_raise_auc_from_0_941_rounding_band_to":r((139*F(9415,10000)+1)/140),
   "empirical_single_threshold_test_tp_hits_at_76_7_pct_on_75":hits(c["testing"]["hcc"],c["test_fixed_sp_gaadpb_conditions"][1],1),
   "empirical_single_threshold_test_tn_hits_at_90_0_pct_on_130":hits(c["testing"]["cld"],c["test_fixed_sp_gaadpb_conditions"][0],1)
 },
 "huang_2022_distinct_analysis_denominators":{
   "case_control_marginal_sum":h["case_control_cases"]+h["case_control_controls"],
   "published_total_all_study_parts":h["final_published_total"]}
}
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
