#!/usr/bin/env python3
"""Recompute published aggregate staging rates. No patient data or network."""
from decimal import Decimal as D, ROUND_HALF_EVEN, ROUND_HALF_UP, ROUND_DOWN, localcontext
from fractions import Fraction as Q
from math import comb, erfc, sqrt
import itertools
import json

STAGES=("I","II","III","IV","V")
PUBLISHED={"MRI":("81.25","78.12","96.88","100.00","100.00"),
           "CT":("71.88","59.38","87.50","100.00","100.00")}
TOTALS={"MRI":"91.25", "CT":"83.75"}
N=32

def fit(k,n,printed,mode=ROUND_HALF_EVEN,scale=1):
    with localcontext() as c:
        c.prec=40
        q=D(printed)
        return (D(scale*k)/D(n)).quantize(D(1).scaleb(q.as_tuple().exponent),rounding=mode)==q

def successes(n,rate,mode=ROUND_HALF_EVEN,scale=1):
    return [k for k in range(n+1) if fit(k,n,rate,mode,scale)]

def half_two_sided(b,c):
    if b+c==0:
        return Q(1)
    return min(Q(1),Q(2*sum(comb(b+c,i) for i in range(min(b,c)+1)),2**(b+c)))

def compare_unpaired(a,b,c,d):
    n=a+b+c+d
    den=(a+b)*(c+d)*(a+c)*(b+d)
    det=abs(a*d-b*c)
    p=Q(n*det**2,den)
    y=Q(n,den)*max(Q(0),Q(det)-Q(n,2))**2
    return {"Pearson_chi2":float(p),"Pearson_two_sided_P":erfc(sqrt(float(p)/2)),
            "Yates_chi2":float(y),"Yates_two_sided_P":erfc(sqrt(float(y)/2))}

li={}
for name in PUBLISHED:
    cand=[successes(N,r,scale=100) for r in PUBLISHED[name]]
    assert all(len(c)==1 for c in cand)
    pp=[c[0] for c in cand]
    ep=[N-r for r in pp]
    assert sum(ep)%2==0
    mistakes=sum(ep)//2
    assert ep[1]==mistakes
    total=Q(sum(pp),N*len(pp))
    assert fit(sum(pp),32*5,TOTALS[name],scale=100)
    li[name]={
       "printed_per_stage_percent":dict(zip(STAGES,PUBLISHED[name])),
       "candidate_correct_per_one_vs_rest_on32":dict(zip(STAGES,pp)),
       "published_total_percent":TOTALS[name],
       "pooled_success_denominator":[sum(pp),N*len(pp)],
       "if_exhaustive_single_label_exact_correct":[N-mistakes,N],
       "if_exhaustive_single_label_exact_accuracy_percent":float(100*Q(N-mistakes,N)),
       "if_exhaustive_single_label_exact_error_count":mistakes,
       "incident_error_counts_per_stage":dict(zip(STAGES,ep)),
       "if_exhaustive_single_label_unordered_error_type_count":{"I_with_II":ep[0],"II_with_III":ep[2]},
       "if_arbitrary_5_binary_decisions_whole_profile_correct_count_bounds":[max(0,N-sum(ep)),N-max(ep)],
       "pooled_minus_single_label_accuracy_percentage_points":float(100*(total-Q(N-mistakes,N)))}

denom_checks={}
for name,i in [("CT",0),("CT",1),("MRI",2)]:
    rate=PUBLISHED[name][i]
    sols=[(k,n) for n in range(1,N+1) for k in successes(n,rate,scale=100)]
    assert sols==[(li[name]["candidate_correct_per_one_vs_rest_on32"][STAGES[i]],32)]
    denom_checks[name+"_"+STAGES[i]]={"rate":rate,"only_candidates_for_denominator_at_most32":sols}

n_bad_m=li["MRI"]["if_exhaustive_single_label_exact_error_count"]
n_bad_c=li["CT"]["if_exhaustive_single_label_exact_error_count"]
paired=[]
for overlap in range(max(0,n_bad_m+n_bad_c-N),min(n_bad_m,n_bad_c)+1):
    b=n_bad_m-overlap
    c=n_bad_c-overlap
    paired.append({"shared_wrong_count":overlap,"discordant_count":b+c,
                   "MRI_only_wrong":b,"CT_only_wrong":c,"P_exact_two_sided":float(half_two_sided(b,c))})
assert [e["shared_wrong_count"] for e in paired if e["P_exact_two_sided"]<.05]==[7]

# Same-case joint synthetic margins, not a reconstruction of any person or actual overlap.
# Five one-vs-rest binary decisions have two errors per wrong single label.
# If 5 both-wrong participants co-miss the same II-linked pair of categories,
# there are 10 shared wrong binary decisions.
o=5
shared_binary_errors=10
illustration={"both_wrong_child_count":o,"both_wrong_binary_decisions":shared_binary_errors,
              "child_level_exact_P":float(half_two_sided(n_bad_m-o,n_bad_c-o)),
              "binary_decision_level_naively_exact_P":float(half_two_sided(2*n_bad_m-shared_binary_errors,
                                                                          2*n_bad_c-shared_binary_errors))}
assert illustration["child_level_exact_P"]>.05>illustration["binary_decision_level_naively_exact_P"]

def find_three_rates(n, mode, block=None):
    out=[]
    for p in (block if block is not None else range(1,n)):
        neg=n-p
        for tp,tn in itertools.product(successes(p,".87",mode),successes(neg,".69",mode)):
            if fit(tp+tn,n,".79",mode):
                out.append({"positive":p,"negative":neg,"TP":tp,"TN":tn})
    return out

ma={}
for tag,mode in [("round_nearest_even",ROUND_HALF_EVEN),("round_nearest_up",ROUND_HALF_UP),("two_decimal_truncation",ROUND_DOWN)]:
    base=next((n for n in range(2,201) if find_three_rates(n,mode)),None)
    fixed_out={}
    for p in (10,14):
        fixed_out[str(p)]={"sensitivity_matching_numerators":successes(p,".87",mode),
                           "specificity_matching_numerators":successes(24-p,".69",mode)}
    ma[tag]={
        "on_reported_24_even_if_stage_support_unknown":find_three_rates(24,mode),
        "on_reported_24_with_stage_support_10_or14":fixed_out,
        "accuracy_matching_numerators_on_24":successes(24,".79",mode),
        "smallest_joint_compatible_total_in2_to200":base,
        "matrices_at_smallest_total":find_three_rates(base,mode) if base is not None else []}
    assert ma[tag]["on_reported_24_even_if_stage_support_unknown"]==[]
assert ma["round_nearest_even"]["smallest_joint_compatible_total_in2_to200"]==28
pairs=10*14
auc_grid=[k for k in range(2*pairs+1) if fit(k,2*pairs,".81")]

jia=[]
for n in range(1,107):
    for a,b in itertools.product(successes(n,"87.8",scale=100),successes(107-n,"69.7",scale=100)):
        jia.append({"train_correct":a,"train_n":n,"test_correct":b,"test_n":107-n})

m,c=li["MRI"],li["CT"]
out={
  "Anhui_32_SIOP_both_modalities":{
     "pooled_accuracy":li,"stage_rates_with_unique_denominator32":denom_checks,
     "paired_exact_McNemar_complete_margins":paired,
     "two_independent_groups_Pearson_and_Yates_if_pooling_5_binary_decisions":compare_unpaired(146,14,134,26),
     "two_independent_groups_Pearson_and_Yates_if_32_single_stage_or_stage_II":compare_unpaired(25,7,19,13),
     "synthetic_not_observed_demonstration_of_test_unit_switch":illustration},
  "Zhejiang_118_COG_Ma_Table2_holdout":{
     "all_stageI_other":[48,70],"training_stageI_other":[38,56],"test_stageI_other":[10,14],
     "published_AUC_sensitivity_specificity_accuracy":[".81",".87",".69",".79"],
     "integer_checks":ma,"candidate_2U_for_ordinary_AUC_on_10x14":auc_grid},
  "Zhejiang_107_Jia_review_scenario":{
    "printed_n_and_feature_count":[107,8],"printed_train_test_accuracy_percent":["87.8","69.7"],
    "if_split_with_one_prediction_per_person_and_no_exclusions":jia}
}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
