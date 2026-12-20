#!/usr/bin/env python3
"""Recompute the published aggregate comparisons; no network access."""
import json
import math
from datetime import date
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist

D = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
A, L, T, R, V = (D[k] for k in ("altorki", "lerut", "time", "ramie", "revate"))
def rounded(x):
    return round(float(x), 10)
def pct(x,n):
    return 100*F(x,n)
def rounded_interval(field):
    a=F(field)
    h=F(1,2*10**len(field.partition(".")[2]))
    return a-h,a+h
def percent_counts(field, n):
    low,high=rounded_interval(field)
    return [x for x in range(n+1) if low<=pct(x,n)<high]
def margin_candidates(field, nmax):
    return [(x,n) for n in range(1,nmax+1) for x in percent_counts(field,n)]
def chisq_and_p(a,n,b,m):
    k=a+b; total=n+m
    chi=F((a*m-b*n)**2*total,n*m*k*(total-k))
    return float(chi),math.erfc(math.sqrt(float(chi)/2))
def fisher(a,n,b,m):
    k=a+b
    obs=math.comb(n,a)*math.comb(m,b)
    numerator=0
    for x in range(max(0,k-m), min(k,n)+1):
        w=math.comb(n,x)*math.comb(m,k-x)
        if w<=obs:
            numerator+=w
    return float(F(numerator,math.comb(n+m,k)))
z975=NormalDist().inv_cdf(.975)
def normal_p(z):
    return math.erfc(abs(z)/math.sqrt(2))
def hr_row(h,lo,hi,p):
    # All conference HRs and both interval endpoints were displayed to three decimals.
    eps=.0005
    se=math.log(hi/lo)/(2*z975)
    se_low=math.log((hi-eps)/(lo+eps))/(2*z975)
    se_high=math.log((hi+eps)/(lo-eps))/(2*z975)
    bounds=[normal_p(abs(math.log(h-eps))/se_low),normal_p(abs(math.log(h+eps))/se_high)]
    center=[math.sqrt((lo-eps)*(hi-eps)),math.sqrt((lo+eps)*(hi+eps))]
    return {"two_sided_p_point":rounded(normal_p(math.log(h)/se)),
            "p_allowed_by_ci_wide_rounding_bounds":list(map(rounded,bounds)),
            "published_p":p, "overlap_with_p_four_place_rounding":bounds[0]<=p+.00005 and bounds[1]>=p-.00005,
            "symmetric_on_log_scale_feasible":center[0]<=h+eps and center[1]>=h-eps,
            "hr_geometric_center_exact_printed_endpoints":rounded(math.sqrt(lo*hi))}
def reconstruct(n1,n0,fields):
    left=margin_candidates(fields[0],n1)
    right=margin_candidates(fields[1],n0)
    rows = [(chisq_and_p(x,n,y,m)[1], (x,n,y,m)) for x,n in left for y,m in right]
    best = min(rows)
    fmin = min((fisher(x,n,y,m),(x,n,y,m)) for x,n in left for y,m in right)
    return {"left_solutions":len(left),"right_solutions":len(right),"pairs":len(rows),
            "exact_full_arms_candidate_counts":[percent_counts(fields[0],n1),percent_counts(fields[1],n0)],
            "min_two_sided_pearson_p":rounded(best[0]),"pearson_witness":best[1],
            "min_two_sided_fisher_p":rounded(fmin[0]),"fisher_witness":fmin[1]}
def diff_stats(x,n,y,m):
    pu=x/n; pc=y/m
    scale=math.sqrt(pu*(1-pu)/n+pc*(1-pc)/m)
    diff=pu-pc
    return {"difference_pp":rounded(100*diff),"ordinary_ci_pp":[rounded(100*(diff-z975*scale)),rounded(100*(diff+z975*scale))],
            "p_against_equal_simple_pearson":rounded(chisq_and_p(x,n,y,m)[1]),"p_against_equal_simple_fisher":rounded(fisher(x,n,y,m)),
            "one_sided_wald_p_against_advantage_15pp":rounded(.5*normal_p((diff-.15)/scale))}
assert A["ac"]+A["scc"]==A["n"] and A["ac_positive"]+A["scc_positive"]==A["joint_positive"]
assert (pct(A["ac_positive"],A["ac"]), pct(A["scc_positive"],A["scc"]))==(F(75,2),F(275,8)) # original prose gives 37% and 34%
assert percent_counts(L["cn_operating_death_pct"],L["n_r0"])==[]
assert R["final_screen"]-sum(R["final_not_randomized"])==sum(R["final_randomized"])==362
assert sum(R["aats"])==sum(R["final_harms"])==358 and R["aats"]==R["final_harms"]
assert [n-m for n,m in zip(R["final_randomized"],R["final_harms"])]==[2,2]
assert sum(V["randomized"])==212 and sum(V["pp"])==203
assert [n-m for n,m in zip(V["randomized"],V["pp"])]==[3,6]
p1=reconstruct(*R["final_randomized"],R["early_left_rln_pct"])
p2=reconstruct(*R["final_harms"],R["early_left_rln_pct"])
assert p1["pairs"]==324 and p2["pairs"]==306
assert min(p1["min_two_sided_fisher_p"],p1["min_two_sided_pearson_p"],p2["min_two_sided_fisher_p"],p2["min_two_sided_pearson_p"])>R["early_left_rln_p"]+.0005
aa={k:hr_row(h,lo,hi,p) for k,h,lo,hi,p in R["aats_hr_rows"]}
assert aa["neo_OS"]["overlap_with_p_four_place_rounding"] and aa["neo_DFS"]["overlap_with_p_four_place_rounding"]
assert not aa["more_nodes_DFS"]["overlap_with_p_four_place_rounding"] and aa["more_nodes_DFS"]["symmetric_on_log_scale_feasible"]
assert not aa["more_nodes_OS"]["symmetric_on_log_scale_feasible"]
early_matches=[percent_counts(p,n) for p,n in zip(R["early_overall_complications_pct"],R["final_harms"])]
assert early_matches==[[88],[74]]
assert round(chisq_and_p(88,181,74,177)[1],3)==R["early_overall_complications_p"]
assert [percent_counts(p,n) for p,n in zip(R["early_severe_complication_pct"],R["final_harms"])]==[[22],[18]]
assert percent_counts(V["review_success_pct"][0],V["cn_review_table_n"][0])==[]
vv=diff_stats(V["success"][0],V["pp"][0],V["success"][1],V["pp"][1])
overlap=[(N-node)+pal-(N-succ) for N,node,pal,succ in zip(V["pp"],V["at_least_one_node"],V["permanent_palsy"],V["success"])]
assert overlap==[0,3]
result={
    "three_field":{"three_counts":[A["ac"],A["scc"],A["n"]],
       "observed_node_positive_exact_pct":[rounded(pct(A["ac_positive"],A["ac"])),rounded(pct(A["scc_positive"],A["scc"])),rounded(pct(A["joint_positive"],A["n"]))],
       "os5_overall_scc_ac":[A["whole_five_os_pct"],A["scc_five_os_pct"],A["ac_five_os_pct"]],
       "lerut_original_n_r0_n":[L["n_original"],L["n_r0"]],"lerut_whole_os_dfs":[L["os5_pct"],L["dfs5_pct"]],
       "lerut_cn_1_4_integer_hits_in_174":percent_counts(L["cn_operating_death_pct"],L["n_r0"]),
       "lerut_alternate_counts_and_rates_pct":[[i,rounded(pct(i,L["n_r0"]))] for i in [2,3]],
       "time_relative_risk_from_counts":rounded(F(T["mie_infection"],T["mie_n"])/F(T["open_infection"],T["open_n"]))},
    "ramie":{"randomized_os":R["final_randomized"],"harms_and_aats_base":R["final_harms"],
       "registry_to_publication_start_different_days":(date(2017,8,2)-date.fromisoformat(R["registry_start_actual"])).days,
       "early_overall_complications_integer_counts":early_matches,
       "early_overall_complications_pearson_fisher":[rounded(chisq_and_p(88,181,74,177)[1]),rounded(fisher(88,181,74,177))],
       "early_left_rln_unadjusted_with_randomized_max":p1,"early_left_rln_unadjusted_with_treated_max":p2,
       "aats_hazard_interval_checks":aa},
    "revate":{"randomized":V["randomized"],"treated_analysis":V["pp"],"component_overlap_counts_from_marginals":overlap,
       "reported_composite_pct":[rounded(pct(x,n)) for x,n in zip(V["success"],V["pp"])],
       "node_present_pct":[rounded(pct(x,n)) for x,n in zip(V["at_least_one_node"],V["pp"])],
       "primary_from_published_counts":vv,
       "review_88_3_possible_count_over_51":percent_counts("88.3",51)}
}
print(json.dumps(result,ensure_ascii=False,sort_keys=True,indent=2))
