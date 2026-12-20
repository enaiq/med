#!/usr/bin/env python3
"""Published group margins and explicitly conditional risk-difference arithmetic."""
import decimal
import json
import math
from fractions import Fraction
from pathlib import Path

d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
s=d["study"]
ppi=s["comparisons"]["PPI"]
asp=s["comparisons"]["Aspirin"]
z=1.959963984540054

def rounding(x, k):
    if k is None:
        return x
    exp=decimal.Decimal(1).scaleb(-k)
    return float(decimal.Decimal(str(x)).quantize(exp,rounding=decimal.ROUND_HALF_UP))

def ci_inverse(ci):
    lo,hi=ci
    if lo<0<hi:
        return {"harm_ray_upper":1/lo,"benefit_ray_lower":1/hi}
    if lo==0 or hi==0:
        return {"unbounded_at_zero":True,"finite_endpoint":1/float(lo or hi)}
    return {"finite_interval":[1/hi,1/lo]}

def wald(report,pdigits=None,cidigits=None,pooled=False):
    x,y=report["case_counts"]
    n,m=report["denominators"]
    a=rounding(float(Fraction(x,n)),pdigits)
    b=rounding(float(Fraction(y,m)),pdigits)
    v=(n*a+m*b)/(n+m)
    se=math.sqrt(v*(1-v)*(1/n+1/m) if pooled else a*(1-a)/n+b*(1-b)/m)
    delta=b-a
    exact=(delta-z*se,delta+z*se)
    rounded=[rounding(i,cidigits) for i in exact]
    fold_and_round=([int(rounding(1/delta,0))]+
          sorted(int(rounding(1/abs(i),0)) for i in rounded)) if all(rounded) else None
    return {"input_two_risks":[a,b],"difference":delta,"se":se,
        "wald_95_raw_endpoints":exact,"wald_95_endpoints_at_requested_precision":rounded,
        "nnt_point_unrounded":1/delta,"signed_inverse":ci_inverse(rounded),
        "magnitudes_only_inverse_integers":fold_and_round}

def wilson(p,n):
    zz=z*z
    div=1+zz/n
    center=(p+zz/2/n)/div
    margin=z*math.sqrt(p*(1-p)/n+zz/4/(n*n))/div
    return center-margin,center+margin

def score_fallback(rep):
    x,y=rep["case_counts"]; n,m=rep["denominators"]
    a,b=x/n,y/m
    la,ua=wilson(a,n);lb,ub=wilson(b,m)
    delta=b-a
    ci=[delta-math.hypot(b-lb,ua-a),delta+math.hypot(ub-b,a-la)]
    return {"Newcombe_Wilson_difference_CI":ci,"signed_inverse":ci_inverse(ci)}

f=s["analyzed_in_EU_table"]; e=s["analyzed_primary_events_in_EU_table"]; rec=s["consolidated_arm_counts_recruited"]
im=s["initial_IM"]
gates=[None,2,3,4,5,6]
opt=[]
for pool in (False,True):
    for p in gates:
        for c in gates:
            if (wald(ppi,p,c,pool)["magnitudes_only_inverse_integers"]==ppi["nnt_published"] and
                wald(asp,p,c,pool)["magnitudes_only_inverse_integers"]==asp["nnt_published"]):
                opt.append({"group_risk_decimal_places":p,"difference_limit_decimal_places":c,
                    "pooled_variance":pool})
out={
 "EU_to_primary_test":{
   "PPI_labeled_EU_equals_ASCO_aspirin_all_four_fields":ppi["quartet_EudraCT_label_PPI"]==asp["quartet_ASCO"],
   "aspirin_labeled_EU_equals_ASCO_PPI_all_four_fields":asp["quartet_EudraCT_label_Aspirin"]==ppi["quartet_ASCO"],
   "PPI_lancet_ASCO_printed_p":[ppi["quartet_lancet"][-1],ppi["quartet_ASCO"][-1]],
   "known_aligned_secondary":[
       ppi["components"]["death"][2:]==s["registry_selected_secondary_positive_controls"]["all_cause_death_PPI"],
       [round(a,2) for a in ppi["components"]["adenocarcinoma"][2:]]==
       [round(a,2) for a in s["registry_selected_secondary_positive_controls"]["adenocarcinoma_PPI"]],
       [round(a,2) for a in asp["components"]["adenocarcinoma"][2:]]==
       [round(a,2) for a in s["registry_selected_secondary_positive_controls"]["adenocarcinoma_Aspirin"]],
       asp["components"]["high_grade_dysplasia"][2:]==s["registry_selected_secondary_positive_controls"]["high_grade_dysplasia_Aspirin"]
   ]},
 "count_roles":{
   "recruited_by_four_group_sum":sum(rec),
   "analyzed_by_four_group_sum":sum(f),
   "recruited_minus_analyzed_by_group":[a-b for a,b in zip(rec,f)],
   "all_four_group_composite_events":sum(e),
   "PPI_derived_primary_counts":[e[1]+e[3],e[0]+e[2]],
   "PPI_derived_primary_denominators":[f[1]+f[3],f[0]+f[2]],
   "aspirin_active_counts_from_allocated_cells":[e[2]+e[3],f[2]+f[3]],
   "residual_between_two_full_no_aspirin_labeled_cells_and_aspirin_comparison_no_aspirin":
       [e[0]+e[1]-asp["case_counts"][1],f[0]+f[1]-asp["denominators"][1]],
   "initial_IM_positive":im["ppi_lower_yes"]+im["ppi_higher_yes"],
   "initial_IM_negative":im["ppi_lower_no"]+im["ppi_higher_no"],
   "initial_IM_remainder_in_PPI_rows":[ppi["denominators"][1]-im["ppi_lower_yes"]-im["ppi_lower_no"],
          ppi["denominators"][0]-im["ppi_higher_yes"]-im["ppi_higher_no"]]
 },
 "crude_risk_difference":{
   "unrounded_wald":{"PPI":wald(ppi),"Aspirin":wald(asp)},
   "candidate_three_digits_unpooled":{"PPI":wald(ppi,3,3),"Aspirin":wald(asp,3,3)},
   "alternative_Newcombe_Wilson":{"PPI":score_fallback(ppi),"Aspirin":score_fallback(asp)},
   "matching_candidates_within_limited_rounding_grid":opt
 }}
assert all(out["EU_to_primary_test"]["known_aligned_secondary"])
assert all(out["EU_to_primary_test"][k] for k in ("PPI_labeled_EU_equals_ASCO_aspirin_all_four_fields","aspirin_labeled_EU_equals_ASCO_PPI_all_four_fields"))
assert out["count_roles"]["PPI_derived_primary_counts"]==ppi["case_counts"]
assert out["count_roles"]["PPI_derived_primary_denominators"]==ppi["denominators"]
assert out["count_roles"]["residual_between_two_full_no_aspirin_labeled_cells_and_aspirin_comparison_no_aspirin"]==[32,255]
assert out["crude_risk_difference"]["candidate_three_digits_unpooled"]["PPI"]["magnitudes_only_inverse_integers"]==ppi["nnt_published"]
assert out["crude_risk_difference"]["candidate_three_digits_unpooled"]["Aspirin"]["magnitudes_only_inverse_integers"]==asp["nnt_published"]
assert out["crude_risk_difference"]["candidate_three_digits_unpooled"]["Aspirin"]["signed_inverse"]=={"harm_ray_upper":-250,"benefit_ray_lower":20}
print(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
