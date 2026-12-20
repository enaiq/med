#!/usr/bin/env python3
"""Reproduce this audit from published aggregate counts; Python standard library only."""
from fractions import Fraction
from itertools import product
from math import comb, exp, floor
from pathlib import Path
import json
import sys

data = json.load(sys.stdin) if "--stdin" in sys.argv else json.loads(
    Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8")
)

def pct(y, n):
    return round(100*y/n, 8)

def match_one_percent_decimal(y, n, tenth):
    return (2*tenth-1)*n <= 2000*y < (2*tenth+1)*n

def pearson(n, x):
    p = sum(x)/sum(n)
    return sum((z-v*p)**2/(v*p*(1-p)) for v,z in zip(n,x) if v) if 0 < p < 1 else 0

def exact_table(n, x):
    """Probability-ordered two-sided hypergeometric test at fixed margins."""
    total = sum(x)
    obs = 1
    for u,v in zip(n,x):
        obs *= comb(u,v)
    weights = []
    for prefix in product(*(range(min(v,total)+1) for v in n[:-1])):
        last = total-sum(prefix)
        if not 0 <= last <= n[-1]:
            continue
        w = comb(n[-1],last)
        for u,v in zip(n,prefix):
            w *= comb(u,v)
        weights.append(w)
    assert sum(weights) == comb(sum(n),total)
    return round(sum(q for q in weights if q <= obs)/sum(weights), 12)

h = data["huang_fdr"]
n,m,e = [h[k] for k in ("enrolled","colonoscopies","advanced_neoplasms")]
N,M,E = map(sum,(n,m,e))
controls = [pearson(n,h["fit_positive"]),pearson(n,h["stool_dna_positive"]),pearson(n,m)]
assert [round(z,3) for z in controls] == h["complete_pearson_printed"]
assert [a+b for a,b in zip(h["cancer"],h["advanced_adenoma"])] == e
assert h["screened_before_exclusions"]-h["excluded"] == N
assert [sum(x) for x in h["apcs_score_frequency_by_tier_at_2_through_7"]] == n

ac = h["age_table_text"]
totals = [
    (ny,my,ey)
    for ny in range(1,N)
    for my in range(1,M)
    if my <= ny and M-my <= N-ny
    and match_one_percent_decimal(my,ny,ac["scoped_young_older_percent_tenths"][0])
    and match_one_percent_decimal(M-my,N-ny,ac["scoped_young_older_percent_tenths"][1])
    for ey in range(E+1)
    if match_one_percent_decimal(ey,my,ac["an_young_older_percent_tenths"][0])
    and match_one_percent_decimal(E-ey,M-my,ac["an_young_older_percent_tenths"][1])
]
assert totals == [(167,62,3)]
ny,my,ey = totals[0]
age_y_only, age_o_only, age_both = [], 0, 0
chi_y,chi_o = ac["scope_young_older_printed_chisquare"]
for a in range(n[0]+1):
    for b in range(n[1]+1):
        nr = (a,b,ny-a-b)
        if not 0 <= nr[2] <= n[2]:
            continue
        no = [v-w for v,w in zip(n,nr)]
        for u in range(max(0,m[0]-no[0]), min(nr[0],m[0])+1):
            for v in range(max(0,m[1]-no[1]), min(nr[1],m[1])+1):
                mr = (u,v,my-u-v)
                mo = [q-w for q,w in zip(m,mr)]
                if not (0 <= mr[2] <= nr[2] and 0 <= mo[2] <= no[2]):
                    continue
                t_y,t_o = pearson(nr,mr),pearson(no,mo)
                yy,oo = abs(t_y-chi_y)<.0005,abs(t_o-chi_o)<.0005
                if yy:
                    age_y_only.append(round(t_o,8))
                age_o_only += oo
                age_both += (yy and oo)

mid=h["a_age_center"]
oldmax_rounded_mean=floor(n[0]*(mid+.5-h["eligibility_min_age"]) /
                        (h["older_start_age"]-h["eligibility_min_age"]))
oldmax_median=n[0]//2
bounds=[
    [y,y+v-k] for y,v,k in zip(e,n,m)
]
sens_floor=Fraction(E,E+n[2]-m[2])
fr = {
    "enrolled":N,"scoped":M,"verified_an":E,"not_scoped":N-M,
    "uptake_percent":[pct(a,b) for a,b in zip(m,n)],
    "verified_an_yield_pct":[pct(a,b) for a,b in zip(e,m)],
    "known_an_per_enrolled_pct":[pct(a,b) for a,b in zip(e,n)],
    "overall_yield_pct_conditioned_on_colonoscopy":pct(E,M),
    "overall_known_an_per_enrolled_pct":pct(E,N),
    "ideal_reference_in_a_discussion_percent":h["ideal_reference_in_a_discussion_percent"],
    "conditional_all_verified_and_unverified_an_count_bounds":bounds,
    "any_positive_sensitivity_bounds_as_fraction":[str(sens_floor),"1"],
    "pearson_positive_controls":list(map(lambda x:round(x,9),controls)),
    "an_pearson_chi2":round(pearson(m,e),9),
    "an_pearson_p_df2":round(exp(-pearson(m,e)/2),12),
    "an_exact_probability_ordered_p":exact_table(m,e),
    "age_summary_older_limit_if_median":oldmax_median,
    "age_summary_older_limit_if_round_to_nearest_integer_mean":oldmax_rounded_mean,
    "a_minimum_colonoscopies_by_age40_to49_if_median_or_rounded_mean":
       [m[0]-oldmax_median,m[0]-oldmax_rounded_mean],
    "age_partitions_with_rounded_participation_and_an_rates":{
        "younger":[ny,my,ey],"older":[N-ny,M-my,E-ey]
    },
    "age_stratified_chi_square_integer_table_check":{
        "matching_younger":len(age_y_only),"matching_older":age_o_only,"matching_both":age_both,
        "older_chisquare_values_when_younger_matches":sorted(age_y_only)
    }
}

j = data["ji_shandong"]
ns=j["referred_for_scope"]
def disjoint(r):
    a,f,g,b,c,z=r
    v=[c,b-c,a-b,g-c,f-g-(b-c),z-a-(f-b)]
    assert min(v)>=0 and sum(v)==z
    return v
roles=["apcs_high_fit100","apcs_high_fit50_99","apcs_high_fit_below50",
       "apcs_lower_fit100","apcs_lower_fit50_99","apcs_lower_fit_below50"]
weights=[6,4,2,3,2,1]
outcomes=("an","crc","advanced_adenoma")
js={
    "repeated_strategy_records":sum(ns),"unique_people":ns[-1],
    "record_count_excess_over_unique_people":sum(ns)-ns[-1],
    "threshold_cross_tab_under_intersection_rule":{
        "cell_order":roles,"people":disjoint(ns)
    },
    "crc_and100_observed_pct":pct(j["crc"][4],ns[4]),
    "crc_and100_printed_pct":j["printed_crc_yield_at_and100"],
    "statistics_by_endpoint":{}
}
for key in outcomes:
    row=j[key]
    T=sum(row)
    k=len(row)
    dz=disjoint(row)
    assert all(w <= v for w,v in zip(dz,disjoint(ns)))
    js["threshold_cross_tab_under_intersection_rule"][key]=dz
    assert sum(a*b for a,b in zip(dz,weights))==T
    numerator=(k-1)*(k*sum(x*x for x in row)-T*T)
    denominator=k*T-sum(w*x*x for w,x in zip(dz,weights))
    q=numerator/denominator
    printed=j["printed_chi_square"][key]
    poss=[d for d in range(1,k*T+1)
          if abs(numerator/d-printed)<.00500000000001]
    one={
        "counts_times_across_repeated_strategies":T,
        "number_memberships_beyond_full_scope_count":T-row[-1],
        "conditional_yield_pct":[pct(x,n) for x,n in zip(row,ns)],
        "detected_per_all_enrolled_pct":[pct(x,ns[-1]) for x in row],
        "fraction_detected_of_colonoscopy_confirmed_pct":[pct(x,row[-1]) for x in row],
        "number_of_colonoscopies_per_record":[round(n/x,8) for x,n in zip(row,ns)],
        "reported_chi_square":printed,
        "ordinary_unpaired_pearson_diagnostic_only":round(pearson(ns,row),9),
        "paired_cochran_q_comparing_capture_not_yield_if_intersection":round(q,9),
        "cochran_q_fixed_column_integer_denominator_candidates_for_printed_value":poss
    }
    js["statistics_by_endpoint"][key]=one
assert all(not js["statistics_by_endpoint"][k][
    "cochran_q_fixed_column_integer_denominator_candidates_for_printed_value"] for k in outcomes)
js["and50_vs_fit50_advanced_neoplasm_complement"]={
    "and50_an_scoped":[j["an"][3],ns[3]],
    "fit50_without_apcs_high_an_scoped":[j["an"][1]-j["an"][3],ns[1]-ns[3]],
    "fisher_p_comparing_conditional_positive_predictive_value_using_disjoint_sets":
      exact_table([ns[3],ns[1]-ns[3]],[j["an"][3],j["an"][1]-j["an"][3]])
}
sp=data["huang_spouses"]
st=data["stephenson"]
cai=data["official_sources"]["cai"]
dong=data["official_sources"]["dong"]
assert cai["crc_any_positive"] == cai["crc_fit"]+cai["crc_additional_hrfq_with_fit_negative"]+cai["crc_hrfq_no_fit"]
out={
    "huang_fdr":fr,"ji_shandong":js,
    "source_controls":{
       "huang_spouses_enrolled_scoped_an":[sum(sp[k]) for k in ("enrolled","colonoscopies","advanced_neoplasms")],
       "stephenson_adenoma_among_original_92_pct":pct(st["original_adenoma_count"],st["original_adenoma_denominator"]),
       "cai_any_positive_crc_increment_vs_fit_pct":pct(cai["crc_any_positive"]-cai["crc_fit"],cai["crc_fit"]),
       "cai_any_positive_an_increment_vs_fit_pct":pct(cai["an_any_positive"]-cai["an_fit"],cai["an_fit"]),
       "dong_crc_among_colonoscoped_pct":[pct(dong["crc_rf_fit"],dong["scoped_rf_fit"]),pct(dong["crc_rf"],dong["scoped_rf"])]
    }
}
print(json.dumps(out,ensure_ascii=False,indent=2))
