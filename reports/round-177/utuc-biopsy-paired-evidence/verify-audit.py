#!/usr/bin/env python3
"""Recalculate the published aggregate counts and exact paired bounds, offline."""
import json
from math import comb,erfc,sqrt
from fractions import Fraction as F
from pathlib import Path
d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
w=d["wang_2021"]; m=d["ma_2017"]
def fl(q): return round(float(q),10)
def pct(k,n): return F(100*k,n)
def match(q,v,places=1):
    v=F(str(v)); h=F(1,2*10**places)
    return v-h<=q<=v+h
def diag(vals, rounded=False):
    tp,fp,fn,tn=vals
    p={"sensitivity":pct(tp,tp+fn),"specificity":pct(tn,tn+fp),"accuracy":pct(tp+tn,sum(vals)),
      "ppv":pct(tp,tp+fp),"npv":pct(tn,tn+fn)}
    return {k:fl(x) for k,x in p.items()} if rounded else p

count=w["positive_in_19"]; n=w["index_detected_and_pathology_positive"]; a=count["CTU"]
assert sum(w["categories_in_published_flow"])==w["enrolled"]
comparisons={}
for method in ["US","cytology","ureteroscopy"]:
    b=count[method]
    x=a; y=n-a; z=b; q=n-b
    chi=F((x+y+z+q)*(x*q-y*z)**2,(x+y)*(z+q)*(x+z)*(y+q))
    rows=[]
    for both in range(max(0,a+b-n),min(a,b)+1):
        left,right=a-both,b-both
        s=left+right
        exact=F(1) if not s else min(F(1),F(2*sum(comb(s,k) for k in range(min(left,right)+1)),2**s))
        mc=F((left-right)**2,s) if s else F(0)
        mc_cc=F(max(abs(left-right)-1,0)**2,s) if s else F(0)
        rows.append((both,left,right,mc,mc_cc,exact))
    comparisons[method]={
      "independent_pearson_chisquare":fl(chi),"independent_pearson_asymptotic_p":fl(erfc(sqrt(float(chi)/2))),
      "printed_chisquare":w["printed_ctu_comparison_chisquare"][method],
      "printed_chisquare_matches_independent_pearson_2_decimals":match(chi,w["printed_ctu_comparison_chisquare"][method],2),
      "nominal_paired_scenarios":[{
        "both_positive":b0,"ctu_only_positive":l,"comparator_only_positive":r,
        "mcnemar_chisquare_no_correction":fl(c),"mcnemar_chisquare_continuity_corrected":fl(cc),
        "mcnemar_two_sided_exact_p":fl(p)} for b0,l,r,c,cc,p in rows],
      "paired_exact_p_bounds":[fl(min(t[-1] for t in rows)),fl(max(t[-1] for t in rows))],
      "max_paired_chi2_no_correction":fl(max(t[3] for t in rows)),
      "max_paired_chi2_continuity_corrected":fl(max(t[4] for t in rows))
    }
assert all(comparisons[z]["printed_chisquare_matches_independent_pearson_2_decimals"] for z in ["US","ureteroscopy"])
assert not comparisons["cytology"]["printed_chisquare_matches_independent_pearson_2_decimals"]
assert comparisons["US"]["paired_exact_p_bounds"][0]<0.05<comparisons["US"]["paired_exact_p_bounds"][1]
assert comparisons["cytology"]["max_paired_chi2_no_correction"]==10
assert comparisons["ureteroscopy"]["paired_exact_p_bounds"]==[0.25,0.25]

wg=w["grade"]
wang_high=[wg["pre_high"]-wg["downgraded"],wg["downgraded"],wg["upgraded"],wg["pre_low"]-wg["upgraded"]]
assert wang_high[0]+wang_high[2]==wg["final_high"] and wang_high[1]+wang_high[3]==wg["final_low"]

targets=m["grade_percent_at_low_grade_as_positive"]
sol=[]
n50=m["grade_with_result"]
for p in range(1,n50):
    q=n50-p
    for tp in range(p+1):
        if not match(pct(tp,p),targets["sensitivity"]): continue
        for tn in range(q+1):
            if not match(pct(tn,q),targets["specificity"]): continue
            fp=q-tn; fn=p-tp
            if min(tp+fp,fn+tn)==0: continue
            tab=[tp,fp,fn,tn]
            if all(match(rate,targets[metric]) for metric,rate in diag(tab).items()):
                sol.append(tab)
assert sol==[[15,10,2,23]]
tg=sol[0]
def refs_unrepresented_in_grade(grade_all,grade):
    tp,fp,fn,tn=grade
    return [grade_all[0]-tp-fn,grade_all[1]-fp-tn,grade_all[2]]
unrepresented_grade=refs_unrepresented_in_grade(m["reference_grade_low_high_unknown"],tg)
assert sum(unrepresented_grade)==m["enrolled"]-n50
n27=m["muscle_with_result"]
mtp=m["muscle_index_yes_confirmed_n"]
mfp=m["muscle_index_yes_n"]-mtp
mfn=m["muscle_index_no_n"]*m["muscle_index_no_but_reference_yes_pct"]//100
mtn=m["muscle_index_no_n"]-mfn
stag=[mtp,mfp,mfn,mtn]
assert stag==[5,0,11,11] and sum(stag)==n27
assert match(diag(stag)["accuracy"],m["muscle_accuracy_pct"])
mus=m["muscle_reference"]
stage_missing=[mus[0]-mtp-mfn,mus[1]-mfp-mtn,mus[2]]
assert sum(stage_missing)==m["enrolled"]-n27
mg=m["reference_grade_low_high_unknown"]
t=m["enrolled"]
assert sum(mg)==t and sum(mus)==t
methods=["sensitivity","specificity","accuracy","ppv","npv"]
journal_seven=[targets[k] for k in methods]+[m["muscle_accuracy_pct"],m["multifocal_accuracy_pct"]]
equal_fields=sum(x==y for x,y in zip(journal_seven,m["conference_same_seven_metric_values"]))
assert equal_fields==7

out={
 "wang_2021":{
  "ctu_comparisons_in_same_19":comparisons,
  "when_high_grade_positive":{"tp_fp_fn_tn":wang_high,"rates_pct":diag(wang_high,True)},
  "published_grade_concordance_by_biopsy_class_pct":[fl(pct(wang_high[0],wg["pre_high"])),fl(pct(wang_high[3],wg["pre_low"]))],
  "comparison_positives_in_whole_58_and_confirmed_19_match_as_aggregates":all(w["all_series_suspect_or_positive"][k]==count[k] for k in w["all_series_suspect_or_positive"])
 },
 "ma_2017":{
  "reference_grade_percent_recomputed": [fl(pct(x,t)) for x in mg],
  "reference_grade_english_percent_matches": [match(pct(x,t),v) for x,v in zip(mg,m["reference_grade_pct_english"])],
  "reference_grade_chinese_percent_matches": [match(pct(x,t),v) for x,v in zip(mg,m["reference_grade_pct_chinese"])],
  "unique_grade_table_low_positive_tp_fp_fn_tn":tg,
  "grade_50_classification_rates_pct":diag(tg,True),
  "grade_coverage_of_76_pct":fl(pct(n50,t)),
  "grade_classifiable_and_correct_among_76_pct":fl(pct(tg[0]+tg[3],t)),
  "out_of_grade_evaluable_set_low_high_undetermined":unrepresented_grade,
  "muscle_positive_table_tp_fp_fn_tn":stag,
  "muscle_27_classification_rates_pct":diag(stag,True),
  "muscle_coverage_of_76_pct":fl(pct(n27,t)),
  "out_of_muscle_evaluable_set_invasion_no_invasion_undetermined":stage_missing,
  "published_point_estimates_matching_conference_fields":equal_fields
 }
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
