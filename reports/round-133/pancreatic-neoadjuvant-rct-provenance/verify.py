#!/usr/bin/env python3
"""Recompute pancreatobiliary trial checks from published, group-level totals."""
import json
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

Z=NormalDist().inv_cdf(.975)

def wald_bound(hr, ci, dp=2):
    """Bounds for conventional two-sided log-Wald P, allowing rounded inputs."""
    d=.5*10**(-dp)
    lo,hi=ci
    se_min=log((hi-d)/(lo+d))/(2*Z)
    se_max=log((hi+d)/(lo-d))/(2*Z)
    z_min=abs(log(hr+d))/se_max
    z_max=abs(log(hr-d))/se_min
    hr_center=exp_log_mid(lo,hi)
    return {"se_bound":[se_min,se_max],"z_bound":[z_min,z_max],
            "p_bound":[erfc(z_max/sqrt(2)),erfc(z_min/sqrt(2))],
            "ci_log_center_on_hr_scale":hr_center}

def exp_log_mid(lo,hi):
    return sqrt(lo*hi)

def pearson2(x1,n1,x2,n2):
    a,b,c,d=x1,n1-x1,x2,n2-x2
    n=n1+n2
    chi=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d))
    return [chi,erfc(sqrt(chi/2))]

def rates(num,den):
    return [100*x/y for x,y in zip(num,den)]

def compute(d):
    es,nu,pre,p2,ne=(d[k] for k in ("esp","nup","pre","pre2","neon"))
    e_min=wald_bound(es["dfs_hr"],es["dfs_ci"])
    assert e_min["p_bound"][0]>.039 and e_min["p_bound"][0]>es["dfs_p_in_abstract"]+.0005
    assert e_min["p_bound"][0]<es["dfs_p_in_body"]<e_min["p_bound"][1]
    assert [sum(es[k]) for k in ("random","full","meeting_full")]==[90,86,88]
    assert sum(es["resected"])==51 and sum(es["r0"])==10
    nn=sum(nu["random"])
    r0=sum(nu["r0"])
    rate=100*r0/nn
    po=pearson2(nu["r0"][0],nu["random"][0],nu["r0"][1],nu["random"][1])
    assert round(rate,1)==nu["printed_body_rate"] and round(po[1],3)==nu["printed_group_p"]
    assert (nn,nu["resected"],r0)==(nu["longterm_random"],nu["longterm_resected"],nu["longterm_r0"])

    yr3=pre["new_os_3y"][0]-pre["new_os_3y"][1]
    yr5=pre["new_os_5y"][0]-pre["new_os_5y"][1]
    within_neoadj=pre["new_os_3y"][0]-pre["new_os_5y"][0]
    assert round(yr3,1)==11.2 and round(yr5,1)==14.0
    assert round(within_neoadj,1)==pre["discussion_differences"][0]
    assert round(yr3,1)!=pre["discussion_differences"][0]
    assert sum(pre["random"])==246
    assert [sum(p2["random"]),sum(p2["mitt"])]==[375,369]

    nb,start=ne["itt"][1],ne["postoperative_started"][1]
    nrate,ncomp=100*start/nb,100*(nb-start)/nb
    assert round(nrate,1)==ne["meeting_rate"] and [round(nrate),round(ncomp)]==ne["abstract_upfront_start"]
    return {
      "espac5":{
        "analysis_layers":[sum(es[k]) for k in ("random","meeting_full","full")],
        "followup_1_year_OS_by_randomized_arm":es["os_1y_arms"],
        "resection_among_final_efficacy_pct":rates([es["resected"][0],sum(es["resected"][1:])],[es["full"][0],sum(es["full"][1:])]),
        "R0_among_resected_pct":rates([es["r0"][0],sum(es["r0"][1:])],[es["resected"][0],sum(es["resected"][1:])]),
        "OS_pair_and_omnibus_p":[es["os_p_pooled"],es["os_p_global"]],
        "DFS_same_estimate_printed_p":[es["dfs_p_in_abstract"],es["dfs_p_in_body"]],
        "DFS_p_given_same_log_Wald_model_and_rounding":e_min
      },
      "nupat01":{
        "R0_total_and_denominators":[r0,nn,nu["resected"]],
        "R0_percent_by_randomized_vs_resected":[rate,100*r0/nu["resected"]],
        "R0_percent_by_randomized_arm":rates(nu["r0"],nu["random"]),
        "difference_to_abstract_pp":nu["printed_abstract_rate"]-rate,
        "Pearson_R0_no_continuity_correction_stat_and_p":po
      },
      "preopanc":{
        "timepoints_months":[36,60],
        "same_time_differences_pp":[round(yr3,8),round(yr5,8)],
        "same_time_diff_rounding_bounds_pp":[[round(yr3-.10,8),round(yr3+.10,8)],[round(yr5-.10,8),round(yr5+.10,8)]],
        "same_neoadjuvant_arm_3_to_5y_pp":round(within_neoadj,8),
        "R0_with_resected_denominator_pct":rates(pre["first_r0"],pre["first_resected"]),
        "R0_with_updated_ITT_denominator_pct":rates(pre["updated_r0_itt"],pre["random"]),
        "OS_report_p_by_version":pre["p_versions"],
        "preopanc2_random_and_mitt":[sum(p2["random"]),sum(p2["mitt"])]
      },
      "neonax":{
        "upfront_adjuvant_started_and_complement_counts":[start,nb-start],
        "upfront_adjuvant_started_and_complement_pct":[nrate,ncomp],
        "upfront_adjuvant_completed_pct":100*ne["postoperatively_completed"][1]/nb,
        "A_minus_B__18_month_mitt_DFS_pp":round(ne["mitt_18m_dfs"][0]-ne["mitt_18m_dfs"][1],8),
        "A_minus_B__mitt_median_DFS_months":round(ne["mitt_median_dfs_months"][0]-ne["mitt_median_dfs_months"][1],8),
        "A_minus_B__ITT_median_DFS_months":round(ne["itt_median_dfs_months"][0]-ne["itt_median_dfs_months"][1],8)
      }
    }

def main():
    d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    print(json.dumps(compute(d),ensure_ascii=False,indent=2,sort_keys=True))

if __name__ == "__main__":
    main()
