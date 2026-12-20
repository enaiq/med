#!/usr/bin/env python3
"""Recompute public aggregate relationships in the D2 postoperative report."""
from fractions import Fraction as Q
from json import dumps, loads
from math import ceil, comb, erfc, fsum, log, sqrt
from pathlib import Path
from statistics import NormalDist

R = lambda x: round(float(x), 10)

def rounded_denominators(count, display_pct, precision=1, cap=1000):
    z = Q(str(display_pct))
    half = Q(1, 2 * 10**precision)
    return [n for n in range(count, cap+1) if z-half <= Q(100*count,n) < z+half]

def binomial(n,p):
    return [comb(n,k)*(p**k)*((1-p)**(n-k)) for k in range(n+1)]

def most_powerful_envelope(n0,n1,p0,p1,alpha):
    # Equality null with the pooled probability, contained in p0=p1.
    # This one-direction simple-vs-simple randomized NP test bounds the
    # exact power of ANY level-alpha test for the full equality null in
    # the independent binomial experiment, including a two-sided test.
    null = (p0+p1)/2
    b0,b1=binomial(n0,null),binomial(n1,null)
    a0,a1=binomial(n0,p0),binomial(n1,p1)
    assert max(abs(fsum(p)-1) for p in (a0,a1,b0,b1)) < 1e-12
    l0=[log(a)-log(b) for a,b in zip(a0,b0)]
    l1=[log(a)-log(b) for a,b in zip(a1,b1)]
    rank=sorted(((l0[i]+l1[j],i,j) for i in range(n0+1) for j in range(n1+1)),reverse=True)
    h0=h1=0.
    for ell,i,j in rank:
        base,alt=b0[i]*b1[j],a0[i]*a1[j]
        if h0+base>=alpha:
            edge=(alpha-h0)/base
            assert 0<=edge<=1
            return {"upper_power":R(h1+edge*alt),"type_I":R(h0+edge*base),"boundary_randomization_probability":R(edge),
                    "boundary_cell":[i,j],"cells":len(rank)}
        h0+=base
        h1+=alt
    raise RuntimeError("Unreachable type-I target.")

def normal_power(p0,p1,a,n):
    dist=NormalDist()
    p=(p0+p1)/2
    delta=p1-p0
    guard=dist.inv_cdf(1-a/2)*sqrt(2*p*(1-p)/n)
    se=sqrt((p0*(1-p0)+p1*(1-p1))/n)
    return dist.cdf((delta-guard)/se) + dist.cdf((-delta-guard)/se)

def normal_required(p0,p1,a,target_power):
    dist=NormalDist()
    p=(p0+p1)/2
    t=dist.inv_cdf(1-a/2)*sqrt(2*p*(1-p))+dist.inv_cdf(target_power)*sqrt(p0*(1-p0)+p1*(1-p1))
    return (t/(p1-p0))**2

def wald_from_width(hr, ab, digits=3):
    a,b=ab
    zcrit=NormalDist().inv_cdf(.975)
    se=log(b/a)/(2*zcrit)
    d=0.5*10**(-digits)
    min_se=log((b-d)/(a+d))/(2*zcrit)
    zmax=max(abs(log(hr-d)),abs(log(hr+d)))/min_se
    return {"se":R(se),"log_center_back_transformed":R(sqrt(a*b)),
            "approx_p_given_published_point_and_width":R(erfc(abs(log(hr))/se/sqrt(2))),
            "smallest_p_over_independent_print_rounding":R(erfc(zmax/sqrt(2)))}

def run(v):
    w=v["wang_trial"]
    d=w["design"]
    p0,p1,a,t=d["p_control"],d["p_experimental"],d["alpha"],d["target_power"]
    half=d["required_n"]//2
    target=d["target_n"]//2
    arms=d["alloc_actual"]
    needed=normal_required(p0,p1,a,t)
    groups=[(half,half),(target,target),tuple(arms)]
    np={}
    for n0,n1 in groups:
        np[f"{n0}/{n1}"]=most_powerful_envelope(n0,n1,p0,p1,a)
        assert np[f"{n0}/{n1}"]["type_I"]==a
        assert np[f"{n0}/{n1}"]["upper_power"]<t
    assert 2*ceil(needed)==942
    safety=w["safety"]
    counts=safety["has_count_any_treatment_related_AE"]+safety["leukopenia"]+[safety["nausea_sox_rt"]]
    safety_calc=[]
    for k,(n,pct) in enumerate(counts):
        field=["any_SOX","any_SOX_RT","leukopenia_SOX","leukopenia_SOX_RT","nausea_SOX_RT"][k]
        named=arms[[0,1,0,1,1][k]]
        other=sum(arms)-named
        sols=rounded_denominators(n,pct)
        assert sols==[named if k<2 else other]
        safety_calc.append({"field":field,"n":n,"published_pct":pct,"named_ITT_n":named,"other_ITT_n":other,
                            "at_named_ITT_pct":R(100*Q(n,named)),"at_other_ITT_pct":R(100*Q(n,other)),
                            "all_compatible_integer_denominators_le_1000":sols})
    artist=v["artist"]
    assert artist["wjgo_2015_table_4_dfs_3y"]==artist["china_oncology_2024_p242_in_named_sequence"]==artist["correct_dfs_3y_in_named_groups"][::-1]
    assert artist["china_retrospective_2017_discussion_in_named_groups"]==artist["correct_dfs_3y_in_named_groups"]
    art2=v["artist2"]
    ab=wald_from_width(art2["HR_sox_vs_s1_body"],art2["CI_sox_vs_s1_body"])
    ac=wald_from_width(art2["HR_soxrt_vs_s1"],art2["CI_soxrt_vs_s1"])
    bc=wald_from_width(art2["HR_soxrt_vs_sox"],art2["CI_soxrt_vs_sox"])
    assert ab["smallest_p_over_independent_print_rounding"]>0.10
    assert 1/art2["HR_sox_vs_s1_abstract"]>1 and 1/art2["HR_soxrt_vs_s1"]>1
    seom=v["seom"]
    assert seom["acts_table_vector"]==seom["classic_table_vector"]
    assert seom["classic_table_vector"][:2]!=seom["classic_mature"]["OS5"]
    cap=v["capital"]
    assert cap["OS5_abstract_asco"]==cap["OS5_final_abstract"]
    cap_k=cap["grade34_AE_counts"]+cap["neutropenia_counts"]
    c_act=[R(100*Q(x,n)) for x,n in zip(cap_k,cap["safety_n"]*2)]
    c_rand=[R(100*Q(x,n)) for x,n in zip(cap_k,cap["random_n"]*2)]
    cp=cap["grade34_AE_pct"]+cap["neutropenia_pct"]
    assert [round(x) for x in c_act]==cp
    return {
        "design":{
           "one_arm_normal_n":R(needed),"two_arm_ceiling_n":2*ceil(needed),
           "ordinary_two_sided_normal_power_no_loss":{str(2*n):R(normal_power(p0,p1,a,n)) for n in (half,target,ceil(needed))},
           "exact_neyman_pearson_upper_power":np,
           "retain_at_20pct_loss":R(d["target_n"]*(1-d["loss_fraction"])),
           "target_to_retain_reported_required_n":ceil(d["required_n"]/(1-d["loss_fraction"])),
           "add_20pct_to_reported_required_n":R(d["required_n"]*(1+d["loss_fraction"])),
        },
        "safety_denominator_checks":safety_calc,
        "public_lock_versions":w["publications"],
        "artist_initial_and_followup":artist,
        "artist2":{
          "reverse_HR_if_it_named_control_first":[R(1/art2["HR_sox_vs_s1_abstract"]),R(1/art2["HR_soxrt_vs_s1"])],
          "published_ID_digit_count":len(art2["printed_registration"][3:]),
          "expected_ID_digit_count":art2["registry_digit_count_definition"],
          "conditional_log_Wald_checks":{"SOX_vs_S1":ab,"SOXRT_vs_S1":ac,"SOXRT_vs_SOX":bc},
          "lower_limit_if_point_and_upper_symmetric_log_Wald":R(art2["HR_sox_vs_s1_body"]**2/art2["CI_sox_vs_s1_body"][1])
        },
        "seom_repeated_OS_fields":len(seom["fields"]),
        "classic_actual_OS":seom["classic_mature"],
        "capital_safety_control":{"actual_safety_set_pct":c_act,"randomized_set_pct":c_rand,"printed_integer_pct":cp,
                                  "number_closing_safety_set":sum(round(x)==y for x,y in zip(c_act,cp)),
                                  "number_closing_randomized_set":sum(round(x)==y for x,y in zip(c_rand,cp))}
    }

if __name__ == "__main__":
    source=Path(__file__).with_name("source-values.json")
    print(dumps(run(loads(source.read_text(encoding="utf-8"))),ensure_ascii=False,indent=2))
