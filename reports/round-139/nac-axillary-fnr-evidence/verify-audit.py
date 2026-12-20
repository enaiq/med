#!/usr/bin/env python3
"""Reproduce checks using public, article-level aggregates and the standard library."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from itertools import product
from math import atan, comb, cos, erfc, pi, sqrt
from pathlib import Path
import json

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def q(x):
    return round(x, 10)

def pct(k, n):
    return q(k * 100 / n)

def round_pct_numerator(p, n, places=2):
    quantum = Decimal(1).scaleb(-places)
    target = Decimal(str(p)).quantize(quantum, rounding=ROUND_HALF_UP)
    return [k for k in range(n+1)
            if (Decimal(100*k) / n).quantize(quantum, rounding=ROUND_HALF_UP) == target]

def fisher_probability_ordered(first, second):
    """Fisher/Freeman–Halton exact enumeration, two-sided probability order."""
    totals = [x+y for x,y in zip(first,second)]
    n = sum(first)
    den = comb(sum(totals), n)
    def weight(v):
        w = 1
        for t,k in zip(totals,v):
            w *= comb(t,k)
        return w
    obs_w = weight(first)
    return Fraction(sum(w for v in product(*(range(t+1) for t in totals))
                        if sum(v) == n and (w := weight(v)) <= obs_w), den)

def independent_pearson(k, n, l, m):
    common = (k+l)/(n+m)
    variance = common*(1-common)*(1/n+1/m)
    z = (k/n-l/m)/sqrt(variance)
    return {"chi_square":q(z*z),"p_df1":q(erfc(abs(z)/sqrt(2)))}

def mcnemar_two_sided(a_only, b_only):
    n = a_only+b_only
    return min(Fraction(1), Fraction(2*sum(comb(n,k) for k in range(min(a_only,b_only)+1)),2**n))

def tail_t(t, df):
    """Two-sided Student tail: x=sqrt(df)*tan(theta) substitution."""
    def simpson(lo, hi, n=8192):
        step = (hi-lo)/n
        weighted = cos(lo)**(df-1)+cos(hi)**(df-1)
        weighted += sum((4 if i%2 else 2)*cos(lo+i*step)**(df-1)
                        for i in range(1,n))
        return weighted*step/3
    return simpson(atan(abs(t)/sqrt(df)),pi/2)/simpson(0.0,pi/2)

def cp_pct(k,n):
    """Clopper–Pearson 95% exact binomial interval (percent), by CDF inversion."""
    def cdf(j,p):
        return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(j+1))
    def invert(j, target):
        lo, hi = 0.0, 1.0
        for _ in range(56):
            mid = (lo+hi)/2
            if cdf(j,mid) > target:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2
    return [q(100*(invert(k-1,.975) if k else 0)),
            q(100*(invert(k,.025) if k<n else 1))]

def couple(first,second):
    return {"exact_p_fraction":str(p := fisher_probability_ordered(first,second)),
            "p":q(float(p))}

c=a["cui"]
g=c["groups"]
whole,A,B,Ac=[g[k] for k in ("all","marker_and_stained","stained","complement_for_marker_and_stained")]
tab=c["table5"]
n,n1,n2=whole["n"],A["n"],B["n"]
res1=sum(A["ypN"][1:])
resall=sum(whole["ypN"][1:])
if_nested_max=min(resall,res1+n2-n1)
fn=[round_pct_numerator(p,k) for p,k in zip(tab["fn_per_group_total_pct"],[n1,n2])]
acc=[round_pct_numerator(p,n) for p in tab["accuracy_pct"]]
assert len(fn[0])==len(fn[1])==len(acc[0])==len(acc[1])==1
f1,f2=fn[0][0],fn[1][0]
errors=[n-acc[0][0],n-acc[1][0]]
mcp=[]
for overlap in range(max(0,sum(errors)-n),min(errors)+1):
    mcp.append(mcnemar_two_sided(errors[0]-overlap,errors[1]-overlap))

m1,m2=tab["detection_time_mean"]
s1,s2=tab["detection_time_sd"]
v1,v2=s1*s1/n1,s2*s2/n2
t=(m1-m2)/sqrt(v1+v2)
df=(v1+v2)**2/(v1*v1/(n1-1)+v2*v2/(n2-1))
pooled=(s1*s1*(n1-1)+s2*s2*(n2-1))/(n1+n2-2)
tpool=(m1-m2)/sqrt(pooled*(1/n1+1/n2))
# A is nested in B; n_B=n_A+1. The largest deletion shift is s_B/sqrt(n_B).
# Discarding a value cannot increase the centered sum of squares; pairwise
# difference SD is at most the sum of the SDs of the paired sets.
# Use the least favorable means and SDs under two-decimal rounding.
assert n2==n1+1
half=.005
sdB=s2+half
tmin=(m1-m2-2*half-sdB/sqrt(n2))*sqrt(n1)/(s1+half+sdB*sqrt((n2-1)/(n1-1)))

cu={
    "all_reference_residual":resall,
    "marker_and_stained_reference_residual":res1,
    "stained_reference_residual_max_if_nested":if_nested_max,
    "table5_fns_implied_by_each_printed_subgroup_total":fn,
    "conventional_marker_and_stained_fnr_pct_if_implied_fn_is_correct":pct(f1,res1),
    "minimum_two_group_intersection_by_size":max(0,n1+n2-n),
    "pcr_vs_ypn0_aggregate_difference_marker_and_stained":A["pcr"]-A["ypN"][0],
    "pcr_vs_ypn0_aggregate_difference_complement":Ac["pcr"]-Ac["ypN"][0],
    "minimum_binary_classification_disagreements_if_same_definition_and_groups":
        abs(A["pcr"]-A["ypN"][0])+abs(Ac["pcr"]-Ac["ypN"][0]),
    "table2_ypn_real_complement_exact":couple(A["ypN"],Ac["ypN"]),
    "table4_ypn_treating_nested_margins_as_independent_exact":couple(A["ypN"],whole["ypN"]),
    "table5_fn_independent_pearson":independent_pearson(f1,n1,f2,n2),
    "table5_fn_independent_fisher":couple([f1,n1-f1],[f2,n2-f2]),
    "table5_accuracy_numerators_if_denominator_all_22":acc,
    "table5_detection_minus_implied_fn": [n1-f1,n2-f2],
    "table5_accuracy_paired_mcnemar_p_range_if_both_defined_on_all_22":
        [q(float(min(mcp))),q(float(max(mcp)))],
    "table5_time_welch_from_displayed":{"t":q(t),"df":q(df),"p_two_sided":q(tail_t(t,df))},
    "table5_time_equal_variance_from_displayed":{"t":q(tpool),"df":n1+n2-2,
                                                "p_two_sided":q(tail_t(tpool,n1+n2-2))},
    "table5_time_nested_paired_bound_after_rounding":{"min_t":q(tmin),"df":n1-1,
                                                    "max_p_two_sided":q(tail_t(tmin,n1-1))},
    "chemotherapy_label_order":c["chemotherapy_labels"]["order"],
    "chemotherapy_n_zh_and_en":[c["chemotherapy_labels"]["zh_abstract_tables_1_4"],
                               c["chemotherapy_labels"]["en_abstract"]],
    "her2_positive_from_table1_n_pct":pct(c["her2_table1"]["positive_n"],n)
}

s=a["swarnkar"]
sums={k:[sum(row[i] for row in s[k]) for i in [1,2]]
      for k in ["table1","table2","table3"]}
old1,old2=s["printed_table1_total"],s["printed_table2_total"]
tx1,tx2=s["text_table1_fraction"],s["text_table2_fraction"]
p1,p2=s["section_3_2_percent"]
sw={
    "displayed_row_count_tables1_to_3":[len(s[k]) for k in sums],
    "sum_body_rows_tables1_to_3":sums,
    "sum_minus_published_total_tables1_to_3":{
        k:[x-y for x,y in zip(sums[k],s["printed_"+k+"_total"])] for k in sums},
    "pct_from_body_rows_tables1_and_2":[pct(*sums[k]) for k in ["table1","table2"]],
    "pct_from_printed_total_rows":[pct(*old1),pct(*old2)],
    "pct_from_text_numerators_and_denominators":[pct(*tx1),pct(*tx2)],
    "exact_95_ci_from_text_numerators_and_denominators_pct":[cp_pct(*tx1),cp_pct(*tx2)],
    "table3_positive_control_rate_pct":pct(*sums["table3"]),
    "independence_arithmetic_effect_of_table_total_choice":{
        "printed_table_totals":independent_pearson(*old1,*old2),
        "text_integer_counts":independent_pearson(*tx1,*tx2),
        "text_rounded_percent_as_fractional_mass":independent_pearson(tx1[1]*p1/100,tx1[1],
                                                                    tx2[1]*p2/100,tx2[1]),
        "body_row_totals":independent_pearson(*sums["table1"],*sums["table2"])
    }
}

tr=a["trials"]
z=tr["z1071"]
zc=tr["z1071_clip"]
ct=tr["Caudle"]
st=tr["SENTINA"]
sn=tr["SN_FNAC"]
b_in,b_out=([zc[f"clip_in_{pos}_sln_false_negative"],zc[f"clip_in_{pos}_residual"]]
            for pos in ["sln","alnd"])
rescued=ct["rescued_by_clipped_node"]
ca_one=ct["sln_alone_fnr"][0]-rescued
out={
 "z1071":{k+"_pct":pct(*z[k]) for k in ["detection_all","cN1_detection","cN2_detection","cN1_ge2_fnr"]} |
     {"cN1_ge2_sln_two_and_at_least_three_fnr_pcts":
        [pct(*z["cN1_ge2_by_sln_n"][k]) for k in ["two","at_least_three"]],
      "reported_post_nac_palpable_or_fixed_sum":
        z["post_nac_axillary_palpation"]["palpable"]+z["post_nac_axillary_palpation"]["fixed_or_matted"]},
 "z1071_clip":{
     "primary_stratum_sln_fnr_clip_in_sln":[*b_in,pct(*b_in)],
     "primary_stratum_sln_fnr_clip_in_alnd":[*b_out,pct(*b_out)],
     "exact_unpaired_location_p":couple([b_in[0],b_in[1]-b_in[0]],[b_out[0],b_out[1]-b_out[0]]),
     "clip_negative_with_residual_divided_by_all_clip_in_sln_pct":
         pct(zc["clip_negative_with_axillary_residual"],zc["clip_in_sln_total"]),
     "site_documented_pct":pct(zc["clip_site_documented"],zc["clip_placed"])
 },
 "Caudle":{
     "clip_alone_pct":pct(*ct["clip_alone_fnr"]),
     "sln_alone_among_identified_pct":pct(*ct["sln_alone_fnr"]),
     "additional_clip_estimates_pct_and_95_cp":{
         str(nc):[pct(ca_one,nc),cp_pct(ca_one,nc)]
         for nc in [ct["sln_identified_residual"],ct["sln_alnd_residual"]]},
     "tad_actually_performed_then_alnd_fnr_pct":pct(ct["tad_false_negative"],ct["tad_alnd_residual"]),
     "tad_actually_performed_then_alnd_fnr_ci_pct":cp_pct(ct["tad_false_negative"],ct["tad_alnd_residual"]),
     "paired_p_if_only_six_rescued_on_common_identified_residual_group":
         q(float(mcnemar_two_sided(rescued,0)))
 },
 "SENTINA":{k+"_pct":pct(*st[k]) for k in st} |
    {"arm_c_fnr_at_least_three_if_exhaustive_partitions":[
        st["arm_c_fnr"][0]-st["arm_c_fnr_one"][0]-st["arm_c_fnr_two"][0],
        st["arm_c_fnr"][1]-st["arm_c_fnr_one"][1]-st["arm_c_fnr_two"][1]]},
 "SN_FNAC":{k+"_pct":pct(*sn[k]) for k in
            ["detection","primary_fnr_any_tumor_cells","sensitivity_fnr_itc_negative"]}
}
assert sums["table3"]==s["printed_table3_total"]
assert [n1-f1,n2-f2]==[x[0] for x in acc]
assert c["printed_p_ypn"]["table2"]==round(cu["table2_ypn_real_complement_exact"]["p"],3)
assert c["printed_p_ypn"]["table4"]==round(cu["table4_ypn_treating_nested_margins_as_independent_exact"]["p"],3)
print(json.dumps({"cui":cu,"swarnkar":sw,"primary_trials":out},ensure_ascii=False,sort_keys=True,indent=2))
