#!/usr/bin/env python3
"""Public group totals and version dates only; no network or individual records."""
import json
import math
from datetime import date
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist

D=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
L,S,T=(D[k] for k in ("lasre","sun","talar"))
def R(x): return round(float(x),9)
def pct(k,n): return 100*F(k,n)
def between(a,b): return (date.fromisoformat(b)-date.fromisoformat(a)).days
def interval(field):
    m=F(field); d=len(field.partition(".")[2]); h=F(1,2*10**d)
    return m-h,m+h
def hits(n,field):
    a,b=interval(field)
    start=max(0,math.ceil(n*a/100))
    end=min(n+1,math.ceil(n*b/100))
    return list(range(start,end))
def den_for(k,field,nmax):
    a,b=interval(field)
    return [n for n in range(k,nmax+1) if a<=pct(k,n)<b]
z=NormalDist().inv_cdf(.975)
def wilson(k,n):
    p=k/n; z2=z*z; den=1+z2/n
    c=(p+z2/(2*n))/den
    h=z*math.sqrt(p*(1-p)/n+z2/(4*n*n))/den
    return c-h,c+h
def newcombe(k1,k0,n1,n0):
    p,q=k1/n1,k0/n0
    lo1,hi1=wilson(k1,n1);lo0,hi0=wilson(k0,n0)
    return 100*(p-q-math.hypot(p-lo1,hi0-q)),100*(p-q+math.hypot(hi1-p,q-lo0))
def test_binary(x,y,n1,n0):
    k=x+y;n=n1+n0
    odds=(x*(n0-y)-y*(n1-x))**2*n/(n1*n0*k*(n-k))
    base=math.comb(n1,x)*math.comb(n0,y)
    num=sum(v for f in range(max(0,k-n0),min(k,n1)+1) if
        (v:=math.comb(n1,f)*math.comb(n0,k-f))<=base)
    return [R(math.erfc(math.sqrt(odds/2))),R(F(num,math.comb(n,k)))]
n1,n0=L["mitt"];N=n1+n0
assert N==1039 and sum(L["randomized"])==1070
assert [x-y for x,y in zip(L["randomized"],L["mitt"])]==L["postrand_excluded"]
assert sum(L["per_protocol"])==969
qq=L["tme_quality_by_arm"]
grades=[sum(a) for a in zip(*qq)]
denq=[sum(a) for a in qq]
date_gap=between(L["registration_dfs_v4"],L["first_enrolled"])
assert date_gap==36
inferred=[den_for(row[0],s,n) for row,s,n in zip(qq,L["abstract_tme_pct"],L["mitt"])]
assert inferred==[[611],[310]] and [a[0] for a in inferred]==denq
cl=L["complications"]
ap=R(pct(cl[0],n1)-pct(cl[1],n0))
comp_ci=newcombe(*cl,n1,n0)
drm=L["negative_drm"]
drm_p=R(pct(drm[0],n1)-pct(drm[1],n0))
drm_ci=newcombe(*drm,n1,n0)
drm_table=float(L["table_drm_difference_pp"])
assert drm_p<0 and drm_table>float(L["table_drm_ci_pp"][-1])
assert comp_ci[-1]>0 and float(L["complications_abstract_ci_pp"][-1])<0
assert f"{comp_ci[0]:.1f}"==L["complications_table_ci_pp"][0]
assert f"{comp_ci[1]:.1f}"==L["complications_table_ci_pp"][1]
assert f"{drm_p:.1f}"==L["body_drm_difference_pp"]
C=L["crt"];CT=sum(C); A=CT+sum(L["preop_single"])
C1=sum(S["y2025_all_preop"]);C2=C1-sum(S["y2025_preop_single"])
nchild=S["y2025_n"];removed=N-nchild
other=S["y2024_crt_subsample"];large=sum(L["randomized"])
assert sum(S["y2025_focus_group_n"])==nchild
assert [a+b for a,b in zip(S["y2025_all_preop"],S["y2025_no_preop"])]==S["y2025_focus_group_n"]
assert CT==634 and A==638 and C1==319 and C2==315
benig=[sum(a) for a in zip(*S["y2025_tme_quality_by_textbook_outcome"])]
assert sum(benig)==nchild and [a-b for a,b in zip(grades,benig)]==[6,1,0]
lower=CT-removed;lower_any=A-removed
other_lower_large=other+nchild-large
other_lower_mitt=other+nchild-N
stage_lower=CT-(sum(L["clinical_stage_ii_iii"])-sum(S["y2025_clin_stage_ii_iii"]))
assert (lower,lower_any,other_lower_large,other_lower_mitt,stage_lower)==(509,513,441,472,588)
# Pure arithmetic counterexample: swapping the Yes/No headings is compatible
# with both published count bounds; the calculation does not infer that it happened.
swapped_any=sum(S["y2025_no_preop"]);swapped_crt=swapped_any-sum(S["y2025_preop_single"])
assert lower_any<=swapped_any<=A and stage_lower<=swapped_crt<=CT
lasre_lap_lwr=nchild-n0
assert lasre_lap_lwr==560
combined=hits(nchild,S["y2025_good_pct"])
assert combined==[685]
def solutions(proportions):
    res=[]
    for n in range(1,nchild):
        for x in hits(n,proportions[0]):
            for y in hits(nchild-n,proportions[1]):
                if x+y in combined:
                    res.append([n,nchild-n,x,y])
    return res
rr=solutions(S["y2025_final_by_arm_pct"]);reversed_print=solutions(S["y2025_conference_by_arm_pct"])
assert len(rr)==len(reversed_print)==4
assert all(lasre_lap_lwr<=x[0]<=n1 for x in rr)
assert all(x[0]<lasre_lap_lwr for x in reversed_print)
target=T["planned_n"];required=T["expected_os_retained"];drop=F(T["anticipated_dropout"])
needed=math.ceil(required/(1-drop))
can_drop=1-F(required,target)
actual=sum(T["randomized"]);actual_used=sum(T["analysis"])
assert (needed,actual,actual_used)==(1138,1115,1089)
out={
 "lasre_short_term":{"published_arms":L["mitt"],"evaluable_tme_n":denq,"percentage_compatible_denominators":inferred,
   "complete_tme_if_using_full_arms_pct":[R(pct(row[0],n)) for row,n in zip(qq,L["mitt"])],
   "complete_tme_in_evaluable_pct":[R(pct(row[0],sum(row))) for row in qq],
   "tme_missing":[n-d for n,d in zip(L["mitt"],denq)],
   "pathology_margin_drm_raw_laparoscopy_minus_open_pp":drm_p,"drm_newcombe_interval_pp":[R(x) for x in drm_ci],
   "complications_raw_diff_pp":ap,"complications_newcombe_interval_pp":[R(x) for x in comp_ci],
   "complications_pearson_and_fisher_p":test_binary(*cl,n1,n0),
   "first_dfs_registration_version_days_before_enrollment":date_gap,
   "sphincter_rates_pct":[R(pct(k,n)) for k,n in zip(L["sphincter_preservation"],L["mitt"])]},
 "lasre_cross_paper":{"parent_crt":CT,"parent_any_preop_from_table":A,"child_count":nchild,"child_any_preop":C1,"child_crt":C2,
    "crt_min_retained":lower,"all_preop_min_retained":lower_any,"crt_min_retained_if_clinical_stage_labels_fixed":stage_lower,
    "broad_minimum_gap_using_only_parent_crt_and_child_any":lower-C1,
    "same_label_minimum_gap":lower-C2,"gap_using_parent_any":lower_any-C1,
    "earlier_crt_restricted_study_count":other,"overlap_for_full_randomized_pool":other_lower_large,
    "overlap_for_common_mitt_pool":other_lower_mitt,"independent_gap_using_full_randomized_pool_and_child_any":other_lower_large-C1,
    "parent_tme_levels":grades,"descendant_tme_levels":benig,"parent_differences":[a-b for a,b in zip(grades,benig)],
    "compatible_aggregate_hypothetical_label_flip_crt":swapped_crt,
    "conditional_arm_solutions_if_same_914":{"total_success_compatible":combined,"lap_minimum_by_parent_arms":lasre_lap_lwr,
    "final_order":[r for r in rr],"reversed_print_order":[r for r in reversed_print]}},
 "talar":{"rounded_recruitment_needed_at_presumed_dropout":needed,"published_plan":target,"gap":needed-target,
    "expected_retained_under_published_plan_at_20pct":R(target*(1-drop)),
    "max_dropout_pct_retaining_910_in_published_plan":R(100*can_drop),
    "actual_randomized":actual,"actual_analyzed_in_reported_3y_dfs":actual_used,
    "analyzed_3y_drop_count":actual-actual_used,
    "public_protocol_lead_days_vs_v10_registry":between(T["protocol_article_online"],T["registry_add_os_primary"]),
    "short_term_pathological_success_pct":[R(pct(k,n)) for k,n in zip(T["publication_short_path_successes"],T["analysis"])]}
}
B = D["bmi"]
rows = B["surgery_open_lap"]
def pearson_four(rows):
    nn=sum(map(sum,rows))
    columns=list(map(sum,zip(*rows)))
    x=sum((row[j]-sum(row)*columns[j]/nn)**2/(sum(row)*columns[j]/nn)
          for row in rows for j in range(2))
    return x, math.erfc(math.sqrt(x/2))+math.sqrt(2*x/math.pi)*math.exp(-x/2)
def removed_x(x):
    return [rows[0],[rows[1][0]-x,rows[1][1]-B["n"][0]+x],*rows[2:]]
search=[]
for x in range(B["n"][0]+1):
    xx, pp=pearson_four(removed_x(x))
    if abs(pp-B["printed_p"]) < .0005:
        search.append(x)
assert search==[14]
adjusted=removed_x(search[0])
assert [sum(row) for row in adjusted]==B["n"]
cross_lap=n1+B["switched_open_to_lap"]-B["switched_lap_to_open"]
cross_open=n0-B["switched_open_to_lap"]+B["switched_lap_to_open"]
assert tuple(map(sum,zip(*adjusted)))==(cross_open,cross_lap)==(307,732)
assert sum(B["apr"])==sum(B["parent_apr"])==317
assert sum(B["comp"])==sum(L["complications"])==150
assert sum(B["sphincter"])==sum(L["sphincter_preservation"])==721
assert B["preop"]==A
assert [round(float(pct(x,sum(rows[1]))),1) for x in rows[1]]==B["printed_normal_percent"]
out["bmi_descendant"]={"published_total":sum(B["n"]),"normal_weight_excess":sum(rows[1])-B["n"][1],
    "adjusted_normal_weight_open_lap":adjusted[1],"adjusted_totals":[cross_open,cross_lap],
    "evaluated_splits":B["n"][0]+1,"matching_open_to_subtract":search,
    "pearson_printed_chi2_and_p":[R(x) for x in pearson_four(rows)],
    "pearson_adjusted_chi2_and_p":[R(x) for x in pearson_four(adjusted)],
    "matched_aggregate_controls":{"apr":sum(B["apr"]),"any_preop":B["preop"],
        "complications":sum(B["comp"]),"sphincter_preserved":sum(B["sphincter"])}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
