#!/usr/bin/env python3
"""Offline reconstruction from public, published totals only."""
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from pathlib import Path

D=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
A=D["safety"]; P=D["pfs"]; O=D["os"]; C=D["crossover"]; CN=D["china"]
def percent(n,d): return 100*F(n,d)
def rate(n,den): return 100*F(n)/F(den)
def pair_pct(ns,ds): return [fmt(percent(n,d)) for n,d in zip(ns,ds)]
def fmt(x): return round(float(x),9)
def nearest_int(x): return (x+F(1,2)).numerator//(x+F(1,2)).denominator
def allowed_for(n,s):
    d=len(s.partition(".")[2]); m=F(s); h=F(1,2*10**d)
    return [k for k in range(n+1) if m-h<=percent(k,n)<m+h]

def cp_lower(k,n):
    if k == 0: return 0.
    c=[math.log(math.comb(n,j)) for j in range(k,n+1)]
    l,h=0.,1.
    for _ in range(52):
        x=(l+h)/2
        if math.fsum(math.exp(v+j*math.log(x)+(n-j)*math.log1p(-x)) for j,v in enumerate(c,k))<.025: l=x
        else: h=x
    return (l+h)/2

def cp(k,n): return [100*cp_lower(k,n),100*(1-cp_lower(n-k,n))]

n=D["n"]; nt=sum(n)
g34=[x+y for x,y in zip(A["g3"],A["g4"])]
g5=[x-y for x,y in zip(A["at_least3"],g34)]
assert g34==[47,7] and g5==[3,2]
assert [sum(z) for z in zip(A["g1"],A["g2"],g34,g5)]==A["any_grade"]
assert [allowed_for(N,p) for N,p in zip(n,A["domestic_grade_values"])]==[[50],[9]]
assert all(nearest_int(percent(a,N))==nearest_int(percent(b,N)) for a,b,N in zip(A["radiation_pt"],A["radiation_grouped"],n))
series=[A["at_least3"],A["sae_patients"]]
r= [[rate(k,y) for k,y in zip(row,A["person_years"])] for row in series]
ri=[[nearest_int(x) for x in rr] for rr in r]
assert ri==[A["printed_exposure_rates_at_least_grade3"],[19,15]]
assert A["printed_exposure_rates_sae"]==[20,15]
# Carry the two-decimal reported exposure as a rounding interval.
y=F(A["person_years"][0]); k=A["sae_patients"][0]; eps=F(1,200)
sae_bounds=[rate(k,y+eps),rate(k,y-eps)]
assert max(sae_bounds)<F("19.5")
need=[z for z in range(n[0]+1) if nearest_int(rate(z,y))==20]
assert need==[56,57]
r2=Decimal(float(r[1][0])).quantize(Decimal(".1"),rounding=ROUND_HALF_UP)
round_twice=int(r2.quantize(Decimal("1"),rounding=ROUND_HALF_UP))
assert round_twice==20

assert sum(O["first_deaths"])==43 and sum(O["second_deaths"])==66 and nt==216
assert allowed_for(nt,O["rounded_first_sample_maturity"])==[43,44]
assert allowed_for(O["planned_final_events"],O["fda_rounded_first_planned_event_fraction"])==[43]
assert allowed_for(nt,O["cda_printed_second_fraction"])==[66]
assert allowed_for(O["planned_final_events"],O["cda_printed_second_fraction"])==[]
actual_alpha=F(O["ema_assessment_first_boundary"]); labelled_alpha=F(O["ema_smpc_first_boundary"])
assert actual_alpha/labelled_alpha==10
assert 100*(1-actual_alpha)==F(O["ema_adjusted_ci_level_pct"])
assert F(O["first_p"])>max(actual_alpha,labelled_alpha)
assert O["domestic_sponsor_median_months"][1]==O["second_ci_lower_months"][0]
assert O["domestic_sponsor_median_months"][1]!=O["second_label_median_months"][1]
assert percent(O["cda_committee_printed_event_count"],O["cda_committee_printed_final_denominator"])==F(230,3)
assert O["cda_committee_printed_event_count"] != sum(O["second_deaths"])
xover,=allowed_for(C["second_placebo_discontinued"],C["second_placebo_osim_pct"])
assert xover==54 and allowed_for(n[1],C["second_placebo_osim_pct"])==[57]
assert allowed_for(n[1],C["cda_committee_rounded_crossover_pct"])==[54]
cn_resp=[allowed_for(N,s)[0] for N,s in zip(CN["n"],CN["birc_reported_orr_pct"])]
cp_ci=[cp(k,N) for k,N in zip(cn_resp,CN["n"])]
assert cn_resp==[17,2]
assert [[nearest_int(F(str(x))) for x in ci] for ci in cp_ci]==[[42,81],[2,45]]
values={
    "grade_counts":{"g3_to_g4":g34,"g5_residual":g5,"grade_3_4_percent":pair_pct(g34,n),
                    "grade_at_least_3_percent":pair_pct(A["at_least3"],n),
                    "radiation_pneumonitis_pt_pct":pair_pct(A["radiation_pt"],n),
                    "radiation_pneumonitis_grouped_pct":pair_pct(A["radiation_grouped"],n)},
    "exposure_adjusted":{"computed_per_100_py":[list(map(fmt,z)) for z in r],
                         "ordinary_one_step_rounds":ri,
                         "osimertinib_sae_rounding_bound":list(map(fmt,sae_bounds)),
                         "printed_20_implied_sae_counts":need,
                         "required_exposure_for_55_to_round_20_max_py":fmt(F(100*k)/F("19.5")),
                         "two_step_one_decimal_then_integer":round_twice},
    "survival":{"first_observed_deaths":sum(O["first_deaths"]),
                "first_share_randomized_pct":fmt(percent(sum(O["first_deaths"]),nt)),
                "first_share_planned_final_pct":fmt(percent(sum(O["first_deaths"]),O["planned_final_events"])),
                "second_observed_deaths":sum(O["second_deaths"]),
                "second_share_randomized_pct":fmt(percent(sum(O["second_deaths"]),nt)),
                "second_share_planned_final_pct":fmt(percent(sum(O["second_deaths"]),O["planned_final_events"])),
                "printed_30_6pct_allowed_count_of_planned_final":allowed_for(O["planned_final_events"],O["cda_printed_second_fraction"]),
                "committee_printed_92_over_120_pct":fmt(percent(O["cda_committee_printed_event_count"],O["cda_committee_printed_final_denominator"])),
                "interim_alpha_ratio":fmt(actual_alpha/labelled_alpha),
                "two_ci_levels_pct":[fmt(100*(1-v)) for v in (actual_alpha,labelled_alpha)],
                "the_single_os_result_p_above_both_thresholds":F(O["first_p"])>max(actual_alpha,labelled_alpha),
                "printed_control_median_minus_primary_update_months":fmt(F(O["domestic_sponsor_median_months"][1])-F(O["second_label_median_months"][1]))},
    "crossover":{"first_after_progression_over_first_progressed_pct":fmt(percent(C["first_placebo_after_bicr_progression"],C["first_placebo_progressed"])),
                 "first_any_ema_over_first_discontinued_pct":fmt(percent(C["first_any_subsequent_ema"],C["first_placebo_discontinued"])),
                 "first_initial_subsequent_over_first_discontinued_pct":fmt(percent(C["first_initial_subsequent_article"],C["first_placebo_discontinued"])),
                 "second_78pct_reconstructed_n":xover,"second_pct_of_69_discontinued":fmt(percent(xover,C["second_placebo_discontinued"])),
                 "second_pct_of_73_randomized":fmt(percent(xover,n[1]))},
    "positive_controls":{"pfs_median_absolute_gain_months":fmt(F(P["birc_median"][0])-F(P["birc_median"][1])),
                         "observed_pfs_event_pct":fmt(percent(sum(P["events"]),nt)),
                         "sequential_crt_n":sum(D["sequential_crt_n"]),
                         "china_n":sum(CN["n"]),"china_orr_reconstruction":cn_resp,
                         "china_orr_cp_ci":[list(map(fmt,z)) for z in cp_ci]}
}
print(json.dumps(values,ensure_ascii=False,indent=2,sort_keys=True))
