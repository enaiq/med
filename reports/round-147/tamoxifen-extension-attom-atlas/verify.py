#!/usr/bin/env python3
"""Recompute aggregate publication correspondences, with no network or patient rows."""
import json
from decimal import Decimal, ROUND_HALF_UP
from math import comb, erfc, exp, log, sqrt
from pathlib import Path
from statistics import NormalDist

v=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
Z=NormalDist().inv_cdf(.975)
D=Decimal

def round_pct(k,n):
    return int((D(100*k)/D(n)).quantize(D("1"),rounding=ROUND_HALF_UP))

def width(s):
    return D(1).scaleb(D(s).as_tuple().exponent)/2

def same(x,s):
    return float(D(s)-width(s))<=x<float(D(s)+width(s))

q=v["trans_2022"]
N,M=q["overall"],q["node_positive"]
bl=[]
for b in q["important_blocks"]:
    a,h,p,r=map(b.get,["overall_count","n_pos_count","overall_pct","n_pos_pct"])
    assert sum(a)==N and sum(h)==M
    row={"block":b["label"],"n_overall":sum(a),"n_node_positive":sum(h)}
    row["overall_pct_arithmetic"]=[round_pct(x,N) for x in a]
    row["node_positive_pct_arithmetic"]=[round_pct(x,M) for x in h]
    row["overall_pct_as_printed"]=p
    row["node_positive_pct_as_printed"]=r
    row["columns_same_slots"]=sum(x==y for x,y in zip(p,r))
    row["n_pos_coherence"]=sum(x==y for x,y in zip(row["node_positive_pct_arithmetic"],r))
    row["overall_self_coherence"]=sum(x==y for x,y in zip(row["overall_pct_arithmetic"],p))
    bl.append(row)
assert sum(r["columns_same_slots"] for r in bl)==21
assert sum(r["n_pos_coherence"] for r in bl)==21
assert sum(r["overall_self_coherence"] for r in bl)==5
lc=[round_pct(k,N) for k in q["main_nodal_control_count"]]
le=[round_pct(k,N) for k in q["endpoints_control_overall"]]
re=[round_pct(k,M) for k in q["endpoints_control_npos"]]
assert lc==q["main_nodal_control_pct"] and le==q["endpoints_control_pcts_overall"] and re==q["endpoints_control_pcts_npos"]
assert q["node_negative"]+M+q["node_unknown"]==N
assert len(q["abstract_attributed_to_overall_effect"])==4
assert q["abstract_attributed_to_overall_effect"]==q["body_npos_effect"]
f2022={"table1_blocks":bl,
       "exact_matched_percentages":21,
       "right_equals_count_based_rounding":21,
       "left_equals_count_based_rounding":5,
       "left_counts_overall_group_size":N,
       "right_counts_n_pos_group_size":M,
       "negative_control_nodal_percentages_overall":lc,
       "negative_control_four_endpoint_pct_overall":le,
       "negative_control_four_endpoint_pct_n_pos":re,
       "overall_ABSTRACT_fields_matching_BODY_n_pos":4,
       "overall_BODY_km":[q["body_overall_km_abs_benefit"],q["body_overall_p"]],
       "n_pos_BODY_km":[q["npos_body_effect_abs"],q["body_npos_effect"][-1]]}

def risk_delta(p5,p10):
    p5x,p10x=D(p5),D(p10)
    half=width(p5)+width(p10)
    return [float(p5x-p10x),float(p5x-p10x-half),float(p5x-p10x+half)]

t=v["trans_2019"]
assert sum(t[k] for k in ("n_node_negative","n_node_positive","n_node_unconfirmed"))==t["HR_confirmed_n"]
risk19={k:risk_delta(*r["risk_5_and_10"]) for k,r in t["analyzed"].items()}
assert risk19["High"][0]==10.2 and risk19["Low"][0]==-0.2
assert risk19["Low"][2]<0
d19={"reduction_5_minus_10_and_rounding_bounds_pp":risk19,
     "domestic_reduction_printed_high_and_low_pp":t["china_consensus_reported_reduction_high_and_low"], 
     "absolute_difference_between_source_and_domestic_low_point_pp":float(D(t["china_consensus_reported_reduction_high_and_low"][1])-D(str(risk19["Low"][0]))),
     "analyzed_node_positive_population":t["n_node_positive"]}
r=v["attom_randomized"]
assert sum(r["arm_n"])==r["year_2013_n"]
assert r["ER_pos_known_n"]+r["ER_untested_n"]==r["year_2013_n"]
l,h,a=map(D,[r["endometrial_lo_reported"],r["endometrial_hi_reported"],r["endometrial_RR_reported"]])
center_max=sqrt(float((l+width(r["endometrial_lo_reported"]))*(h+width(r["endometrial_hi_reported"]))))
center_min=sqrt(float((l-width(r["endometrial_lo_reported"]))*(h-width(r["endometrial_hi_reported"]))))
point_min=float(a-width(r["endometrial_RR_reported"]))
assert center_max<point_min
e1,e0=r["endometrial_cancer_cases"]
n1,n0=r["arm_n"]
p1,p0=e1/n1,e0/n0
rr=p1/p0
se=sqrt(1/e1-1/n1+1/e0-1/n0)
c1=e1+e0
tail=lambda k:comb(c1,k)*comb(n1+n0-c1,n1-k)
lower,upper=max(0,n1-(n1+n0-c1)),min(n1,c1)
w=tail(e1)
fisher=sum(tail(k) for k in range(lower,upper+1) if tail(k)<=w)/comb(n1+n0,n1)
attom={"ER_known_plus_untested":[r["ER_pos_known_n"],r["ER_untested_n"]],
       "ER_untested_percent":100*r["ER_untested_n"]/r["year_2013_n"],
       "isolated_HR_positive_label_in_translational_ASCO_n":t["conference_parent_label_n"],
       "enrollment_difference_2013_minus_2008":r["year_2013_n"]-r["year_2008_n"],
       "nominal_randomized_denominator_risks_percent":[100*p1,100*p0],
       "descriptive_risk_ratio_and_Wald_ci":[rr,exp(log(rr)-Z*se),exp(log(rr)+Z*se)],
       "descriptive_Fisher_two_sided_p":fisher,
       "conventional_log_Wald_geometric_center_bounds_with_rounding":[center_min,center_max],
       "printed_ratio_lower_rounding_bound":point_min,
       "nominal_SE_from_left_and_right_relative_to_printed_point":[log(float(a/l))/Z,log(float(h/a))/Z]}
atlas=v["atlas"]
assert atlas["n_ER_pos"]+atlas["n_ER_neg"]+atlas["n_ER_unknown"]==atlas["n_safety"]
rrpost={k:[float(D(x[1])-D(x[0])),100*(1-float(D(x[0])/D(x[1])))] for k,x in atlas["cumulative_risks_continue_and_stop"].items()}
def peto(o,s):
    beta=o/s
    se=1/sqrt(s)
    return [exp(beta),exp(beta-Z*se),exp(beta+Z*se)]
def grid(s):
    f=float(s); h=float(width(s))
    return [f-h+i*2*h/200 for i in range(1,200)]
atlas_repro=[]
for row in atlas["logrank_table2"]:
    o,s=map(float,[row["o_minus_e"],row["variance"]])
    pp=peto(o,s)
    printed=row["RR_CI"]
    matches=None
    for oo in grid(row["o_minus_e"]):
        for ss in grid(row["variance"]):
            z=peto(oo,ss)
            if all(same(x,ppp) for x,ppp in zip(z,printed)):
                matches={"O_minus_E":oo,"V":ss,"result":z}
                break
        if matches is not None:
            break
    atlas_repro.append({"label":row["label"],"recomputed_with_printed_O_minus_E_and_V":pp,
                       "two_sided_logrank_p":erfc(abs(o)/sqrt(2*s)),"printed":printed,
                       "joint_actual_candidate_inside_rounding_envelope":matches})
assert all(row["joint_actual_candidate_inside_rounding_envelope"] is not None for row in atlas_repro)
a_table=atlas["logrank_table2"][0]["RR_CI"]
assert a_table[-1]==r["endometrial_hi_reported"]
atlas_summary={"point_difference_in_printed_uterine_CI_lower_bound":float(l-D(a_table[1])),
               "same_endometrial_CI_upper_bound":r["endometrial_hi_reported"],
               "five_to_fourteen_year_abs_pp_and_relative_percent":rrpost,
               "ATLAS_ER_pos_node_positive_count":sum(atlas["ERpos_N1to3"]+atlas["ERpos_N4plus"]),
               "ATLAS_ER_pos_node_positive_pct":100*sum(atlas["ERpos_N1to3"]+atlas["ERpos_N4plus"])/atlas["n_ER_pos"],
               "ATLAS_logrank_reproductions":atlas_repro}
assert sum(v["ideal"]["extended_arms_N"])==v["ideal"]["randomized_N"]
print(json.dumps({"2022_trans_attom":f2022,"2019_sign":d19,"aTTom_2013":attom,"ATLAS":atlas_summary},ensure_ascii=False,indent=2,sort_keys=True))
