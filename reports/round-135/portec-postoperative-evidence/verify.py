#!/usr/bin/env python3
"""Read manually transcribed published aggregates; use only standard-library offline checks."""
import json, itertools
from fractions import Fraction
from math import comb, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

d=json.loads(Path(__file__).with_name("source-values.json").read_text())
g,p,a,r,n=(d[k] for k in ("gog99","portec2","aal","ruan","registration"))
def rnd(x): return round(float(x),9)
def pct(x,y): return rnd(Fraction(100*x,y))
def pp(z): return rnd(z[0]-z[1])
def fisher(x,nx,y,ny):
    total=x+y
    N=nx+ny
    mass=lambda i: comb(nx,i)*comb(ny,total-i)
    obs=mass(x)
    return rnd(Fraction(sum(mass(i) for i in range(max(0,total-ny), min(nx,total)+1) if mass(i)<=obs),comb(N,total)))
def extend90(l,u):
    z=NormalDist()
    ratio=z.inv_cdf(.975)/z.inv_cdf(.95)
    m=(log(l)+log(u))/2
    w=(log(u)-log(l))*ratio/2
    return exp(m-w),exp(m+w)
l,u=g["hir_ci"]
corners=[extend90(L,U) for L,U in itertools.product([l-.005,l+.005],[u-.005,u+.005])]
assert all(min(y[i] for y in corners)>g["hir_ci"][i]+.005 for i in (1,))
assert max(y[0] for y in corners)<l-.005
assert sum(g["eligible_nat_ebrt"])==392
assert all(h+i==j for h,i,j in zip(g["hir_evt"],g["lir_evt"],g["first_recurrence_evt_nat_ebrt"]))
assert p["os_count_table"]==p["os_count_text"][::-1]
assert sum(p["os_count_table"])==sum(p["os_count_text"])==p["os_evt_total"]
assert sum(p["arms"])==n["current_actual"]==427
for m,k in zip(p["arms"],("allocation_ebrt","allocation_vbt")): assert sum(p["flow2018"][k].values())==m
ft={k:sum(v[k] for v in p["flow2018"].values()) for k in ("ebrt_only","vbt_only","both","neither")}
s=p["safety2010"]
assert ft["ebrt_only"]==s["ebrt_n"]
assert ft["vbt_only"]+ft["both"]==s["vbt_n"]
assert sum(ft.values())==427
assert [a+b for a,b in zip(p["risk_plus"],p["risk_minus"])]==p["confirmed_hir"]
assert p["reviewed"]==416
assert sum(r["gog249_stage"])==r["gog249_local_n"]
assert sum(r["portec_stage"])==r["portec_local_n"]
assert sum(a["long_arms"])==568
os=lambda seq:[pct(x,y) for x,y in zip(seq,p["arms"])]
tot=lambda k:fisher(p[k][0],p["arms"][0],p[k][1],p["arms"][1])
out={
 "GOG99":{
 "all_randomized_and_eligible":[g["randomized"],sum(g["eligible_nat_ebrt"])],
 "hir_24m_observed_NAT_minus_RT_pp":pp(g["hir_24m"]),
 "hir_48m_observed_NAT_minus_RT_pp":pp(g["hir_48m"]),
 "lir_48m_observed_NAT_minus_RT_pp":pp(g["lir_48m"]),
 "hir_90ci_geometric_center":rnd(sqrt(l*u)),
 "standard_log_Wald_95ci_same_center_width_from_90ci":[rnd(y) for y in extend90(l,u)],
 "standard_log_Wald_95ci_endpoints_rounding_ranges":[[rnd(min(y[i] for y in corners)),rnd(max(y[i] for y in corners))] for i in (0,1)],
 "confidence_labels":[g["ci_level_original"],*g["ci_level_guides"]]
 },
 "PORTEC2":{
 "itt_EBRT_VBT":p["arms"],
 "OS_table_counts_EBRT_VBT":p["os_count_table"],"OS_text_counts_EBRT_VBT":p["os_count_text"],"OS_total_deaths":p["os_evt_total"],
 "crude_death_percent_table_EBRT_VBT":os(p["os_count_table"]),
 "crude_death_percent_text_EBRT_VBT":os(p["os_count_text"]),
 "rounded_distant_P_bands_separated":(p["distant_p_text"]+.005)<(p["distant_p_table"]-.005),
 "fisher_two_sided_bare_counts_any_pelvic":tot("pelvic_evt"),
 "fisher_two_sided_bare_counts_isolated_pelvic":tot("isolated_pelvic_evt"),
 "fisher_two_sided_bare_counts_total_vaginal":tot("vaginal_evt"),
 "three_nested_descriptive_populations_itt_reviewed_confirmed": [sum(p["arms"]),p["reviewed"],sum(p["confirmed_hir"])],
 "risk_positive_negative_confirmed_plus_adjusted":[sum(p["risk_plus"]),sum(p["risk_minus"]),sum(p["confirmed_hir"]),sum(p["table3_complete"])],
 "as_treated_categories":ft,"reconstructed_safety_n_EBRT_VBT":[ft["ebrt_only"],ft["vbt_only"]+ft["both"]],
 "acute_GI_safety_percent_EBRT_VBT":[pct(s["ebrt_events"],s["ebrt_n"]),pct(s["vbt_events"],s["vbt_n"])]
 },
 "Norwegian_trial":{
 "combined_minus_VBT_subgroup_pp_in_CN_guides":rnd(-pp(a["guide_subgroup_mortality_pct"])),
 "combined_minus_VBT_subgroup_pp_in_Onstad_citation":rnd(-pp(a["ijgc_subgroup_cancer_mortality_pct"])),
 "difference_between_citations_pp":rnd(2*abs(pp(a["guide_subgroup_mortality_pct"]))),
 "long_study_size":sum(a["long_arms"]),"p_decimal_ratio":rnd(a["long_original_p"]/a["asco_post_p_printed"])
 },
 "Chinese_13_center_study":{
 "GOG249_stage_n":r["gog249_stage"],"GOG249_stage_pct":[pct(v,r["gog249_local_n"]) for v in r["gog249_stage"]],
 "GOG249_stage_reported_pct_sum":rnd(sum(r["gog249_stage_print"])),
 "PORTEC_stage_pct":[pct(v,r["portec_local_n"]) for v in r["portec_stage"]],
 "PORTEC_radiation_pct":[pct(v,r["portec_local_n"]) for v in r["portec_arm_n"]]
 }}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
