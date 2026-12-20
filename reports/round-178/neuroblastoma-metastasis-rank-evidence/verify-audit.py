#!/usr/bin/env python3
"""Recalculate reported diagnostic aggregates offline (no patient data)."""
import json
from decimal import Decimal, ROUND_HALF_UP, localcontext
from fractions import Fraction as F
from math import comb, ceil, floor
from pathlib import Path
d=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
study=d["cn_2026"]; ne=study["enrolled"]; sites=study["sites"]
def fl(x): return round(float(x),10)
def frac(v): return F(str(v))
def pct(k,n): return F(100*k,n)
def round_half_up(v, places):
    with localcontext() as ctx:
        ctx.prec=30
        return (Decimal(v.numerator)/Decimal(v.denominator)).quantize(Decimal(1).scaleb(-places),rounding=ROUND_HALF_UP)
def integer_hits(n, value, places, first_places=None):
    z=Decimal(str(value))
    oo=[]
    for k in range(n+1):
        q=pct(k,n)
        if first_places is not None:
            q=F(round_half_up(q,first_places))
        if round_half_up(q,places)==z: oo.append(k)
    return oo
def feasible_products(u,auc,places=3):
    a=frac(auc)
    h=F(1,2*10**places)
    lo,hi=1-a-h,1-a+h
    return [ceil(u/hi),floor(u/lo)]

rank={}
for site,x in sites.items():
    m=x["reference_positive"]; n=x["reference_negative"]
    check={}
    for method,raw in x["u_by_score"].items():
        u=frac(raw); auc=1-u/(m*n)
        rr={"published_u":raw,"empirical_auc_if_same_rank_sample":fl(auc)}
        if method in x["abstract_auc_by_score"]:
            a=x["abstract_auc_by_score"][method]
            rr["published_auc"]=a
            rr["three_decimal_match"]=round_half_up(auc,3)==Decimal(str(a))
            rr["possible_integer_products_for_published_pair"]=feasible_products(u,a)
        check[method]=rr
    rank[site]={"reference_positive":m,"reference_negative":n,"reference_evaluable":m+n,
       "outside_reference_evaluation_count":ne-m-n,"scores":check}
b=rank["bone"]["scores"]
bl,bf=b["LBR"],b["SUVmax"]
assert not bl["three_decimal_match"] and bf["three_decimal_match"]
assert all(v["three_decimal_match"] for v in rank["marrow"]["scores"].values())
assert bl["possible_integer_products_for_published_pair"]==[1556,1576]
assert bf["possible_integer_products_for_published_pair"]==[1593,1600]
assert bl["possible_integer_products_for_published_pair"][1]<bf["possible_integer_products_for_published_pair"][0]
ly=rank["lymph"]["scores"]
assert ly["LBR"]["possible_integer_products_for_published_pair"]==[1528,1536]
assert ly["SUVmax"]["possible_integer_products_for_published_pair"]==[1537,1547]
assert not ly["LBR"]["three_decimal_match"] and ly["SUVmax"]["three_decimal_match"]
lyp,lyn=sites["lymph"]["reference_positive"],sites["lymph"]["reference_negative"]
largest_restricted_subset_product=max((lyp-1)*lyn,lyp*(lyn-1))
assert largest_restricted_subset_product<ly["LBR"]["possible_integer_products_for_published_pair"][0]
qly=study["lymph_quantitative"]
ly_workpoints={method:[
    integer_hits(lyp,qly["sensitivity_percent"][method],1),
    integer_hits(lyn,qly["specificity_percent"][method],1)
] for method in ["LBR","SUVmax"]}
assert ly_workpoints=={"LBR":[[22],[42]],"SUVmax":[[24],[44]]}
nalt=sites["bone"]["reference_negative"]-1
alt={k:fl(1-frac(v)/(sites["bone"]["reference_positive"]*nalt)) for k,v in sites["bone"]["u_by_score"].items()}

l=study["lymph_qualitative"]; lp=sites["lymph"]["reference_positive"]; ln=sites["lymph"]["reference_negative"]
if not l["all_mibg_true_positives_also_fdg_true_positive"]:
    raise ValueError("nested true-positive premise required")
lm=integer_hits(lp,l["sensitivity_percent"]["MIBG"],1)
lf=integer_hits(lp,l["sensitivity_percent"]["FDG"],1)
assert lm==[20] and lf==[25] and lp-lf[0]==l["both_missed_reference_positives"]
only=lf[0]-lm[0]
true_positive_pair_p=F(2,2**only)
assert true_positive_pair_p==F(1,16)
fdg_neg=integer_hits(ln,l["specificity_percent"]["FDG"],1)
assert fdg_neg==[46]
assert sum(l["published_false_positive_counts_shared_and_fdg_only"])==ln-fdg_neg[0]

precision={}
for name,n,rate in [
    ("lymph_mibg_qualitative_specificity",ln,l["specificity_percent"]["MIBG"]),
    ("marrow_lbr_quantitative_specificity",sites["marrow"]["reference_negative"],study["marrow_quantitative_specificity_percent"]["LBR"]),
    ("lymph_fdg_qualitative_specificity",ln,l["specificity_percent"]["FDG"]),
    ("marrow_suvmax_quantitative_specificity",sites["marrow"]["reference_negative"],study["marrow_quantitative_specificity_percent"]["SUVmax"])
]:
    direct=integer_hits(n,rate,1)
    twice=integer_hits(n,rate,1,first_places=2)
    precision[name]={"nominal_negative_n":n,"printed_percent":rate,
        "one_step_rounding_counts":direct,"two_step_rounding_counts":twice,
        "exact_tn_over_n_pct_represented_by_two_step_counts":[fl(pct(k,n)) for k in twice]}
assert precision["lymph_mibg_qualitative_specificity"]["one_step_rounding_counts"]==[]
assert precision["lymph_mibg_qualitative_specificity"]["two_step_rounding_counts"]==[56]
assert precision["marrow_lbr_quantitative_specificity"]["one_step_rounding_counts"]==[]
assert precision["marrow_lbr_quantitative_specificity"]["two_step_rounding_counts"]==[61]
t=d["trial_timepoints"]
for k in ["skeletal_siopen_rescoring_cog_a3973","skeletal_siopen_rescoring_hr_nbl1"]:
    q=t[k]
    assert q["baseline_reviewed"]-q["excluded"]==q["baseline"]

out={"same_sample_rank_checks_by_site":rank,
     "one_fewer_bone_negative_hypothesis":{"n_reference_negative":nalt,"empirical_auc_at_published_u":alt},
     "lymph_reference_positive_pair":{
         "reference_positive_n":lp,"both_methods_positive":lm[0],"fdg_only_positive":only,"mibg_only_positive":0,
         "both_methods_negative":lp-lf[0],"paired_exact_two_sided_p_on_reference_positives":fl(true_positive_pair_p),
         "sensitivity_pct_FDG":fl(pct(lf[0],lp)),
         "sensitivity_pct_simple_or_on_reference_positives":fl(pct(lf[0],lp))},
     "lymph_quantitative_point_tp_tn_integer_candidates":ly_workpoints,
     "lymph_max_positive_negative_product_in_strict_subsets_of_reported_reference_group":largest_restricted_subset_product,
     "precision_examples":precision,
     "separate_scoring_studies_reported_counts_not_added":t}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
