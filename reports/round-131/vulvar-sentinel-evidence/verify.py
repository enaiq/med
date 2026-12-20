#!/usr/bin/env python3
"""Offline checks confined to published aggregate counts and estimate labels."""
import json
from fractions import Fraction
from pathlib import Path
from math import comb, sqrt, erfc

z=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
a,b,c,d,e,f=(z[k] for k in ("v1","v2","gog173","gog37","cn_figo","cn_cjco"))

def F(x):return Fraction(str(x))
def rate(k,n):return float(Fraction(100*k,n))
def compatible(k,n,p,d=1):
    pad=Fraction(1,2*10**d)
    return F(p)-pad<=Fraction(100*k,n)<F(p)+pad
def fit(n,p):return [k for k in range(n+1) if compatible(k,n,p)]
def rr(k,n,h,m):
    N=n+m
    x=N*(k*m-h*n)**2/(n*m*(k+h)*(N-k-h))
    wt0=comb(n,k)*comb(m,h)
    wt=sum(comb(n,a)*comb(m,k+h-a) for a in range(max(0,k+h-m),min(k+h,n)+1) if comb(n,a)*comb(m,k+h-a)<=wt0)
    return x,erfc(sqrt(x/2)),float(Fraction(wt,comb(N,k+h)))
def diag(M):
    (tp,fp),(fn,tn)=M
    return {"sensitivity_percent":rate(tp,tp+fn),"false_negative_percent":rate(fn,tp+fn),"npv_percent":rate(tn,tn+fn),"false_negative_predictive_percent":rate(fn,tn+fn)}

assert a["sentinel_positive"]+a["sentinel_neg"]==a["assessable"]
assert a["unifocal_all"]+a["multifocal_all"]==a["assessable"]
assert a["unifocal_negative"]+a["multifocal_negative"]==a["sentinel_neg"]
assert a["unilateral"]+2*(a["assessable"]-a["unilateral"])==a["groins"]
assert fit(a["assessable"],2.3)==[]
assert fit(a["unifocal_negative"],2.3)==[a["groin_event_unifocal_negative"]]
AA=a["adverse"]; T=AA["erysipelas_eval_n"]; E=AA["erysipelas_total_events"]
possible=[]
for n in range(1,T):
    for k in range(max(0,E-(T-n)),min(E,n)+1):
        if compatible(k,n,AA["published_in_name_order"][0]) and compatible(E-k,T-n,AA["published_in_name_order"][1]):
            possible.append([k,n,E-k,T-n])
assert possible==[[4,68,15,49]]
assert AA["later_model_with_radiotherapy"]==[49,117]
assert all(compatible(x,n,p) for x,n,p in AA["other_table_positives"])
rt_stats=rr(15,49,4,68)
assert all(p>AA["original_threshold"] for p in rt_stats[1:])

counts=[fit(n,p) for n,p in zip(c["map_types"],c["map_reported_false_negative_percent"])]
assert counts==[[4],[2],[5]]
assert sum(c["map_types"])==c["mapped"] and sum(x[0] for x in counts)==c["false_negative"]
upper=Fraction(c["true_metastatic"],100)*(max(map(F,c["map_reported_false_negative_percent"]))+Fraction(1,20))
assert upper<c["false_negative"]

assert b["registered"]-b["ineligible"]==b["eligible"]==b["positive"]+b["negative"]
assert b["micro_n"]+b["macro_n"]==b["positive"]
assert sum(b["micro_groups"].values())==b["micro_n"] and sum(b["macro_groups"].values())==b["macro_n"]
assert sum(d["random_sizes"])==114
q={"v1":{
   "flow":[a["registered"],a["assessable"],a["sentinel_neg"],a["unifocal_negative"]],
   "groin_arithmetic_one_side_both":[a["unilateral"],a["assessable"]-a["unilateral"],a["groins"]],
   "empirical_groin_recurrence_by_appropriate_sets":[rate(a["groin_event_unifocal_negative"],a["unifocal_negative"]),rate(a["groin_event_negative"],a["sentinel_neg"])],
   "hypothesis_403_contains_2_3_percent_as_one_decimal_simple_count":fit(a["assessable"],2.3),
   "reported_abstract_raw_vs_body_actuarial_ci":[a["abstract_raw_ci"],a["body_actuarial_ci"]],
   "two_erysipelas_rate_cells_only_reconstruction_low_then_high":possible,
   "labeled_risk_difference_rt_minus_no_rt_pp":rate(15,49)-rate(4,68),
   "erysipelas_conditioned_x2_pearson_fisher":rt_stats,
   "other_table_rates":[rate(x,n) for x,n,p in AA["other_table_positives"]]
  },
  "v2":{
   "eligible_flow":[b["registered"],b["eligible"],b["positive"]],
   "micro_no_rt_total_distinguished_from_no_further_treatment":[b["micro_n"]-b["micro_groups"]["radiotherapy"],b["micro_groups"]["no_further_treatment"]],
   "macro_treatment_denominators_radiotherapy_ifl_none":[b["macro_groups"][x] for x in ("radiotherapy_no_ifl","ifl_both","none")],
   "macro_ifl_also_radiotherapy_separate":b["macro_ifl_and_rt"],
   "macro_figure_3_compared_radiotherapy_ifl_total":b["macro_groups"]["radiotherapy_no_ifl"]+b["macro_groups"]["ifl_both"]
  },
  "gog173":{
   "reported_all_mapped_denominator_method_specific_false_negatives":counts,
   "conditional_true_positive_pool_event_upper_bound_before_rounding":float(upper),
   "conditional_integer_max_false_negatives":upper.numerator//upper.denominator,
   "reported_false_negatives":c["false_negative"],
   "diagnostic_metrics":{k:diag(c[k]) for k in ("patient_table","groin_table","small_table","large_table","v1_proxy_table")}
  },
  "gog37":{
   "randomized_sizes_original_1986_and_2009":d["random_sizes"],
   "published_cjco_minus_primary_enrollment":f["gog37_enrollment"]-sum(d["random_sizes"]),
   "two_six_year_os_plus_explicit_tests":[[d["early_os_two_year"],d["early_p"]],[d["long_os_six_year"],d["long_os_p"]]],
   "six_year_cancer_death_plus_its_test":[d["cancer_death_six_year"],d["cancer_death_p"]]
  }}
print(json.dumps(q,ensure_ascii=False,sort_keys=True,indent=2))
