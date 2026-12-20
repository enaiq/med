#!/usr/bin/env python3
"""Offline checks for public group counts and printed regression summaries."""
from fractions import Fraction as Q
from math import comb, erfc, exp, log, pi, sqrt
from statistics import NormalDist
import json

def pearson(rows):
    n=sum(map(sum,rows))
    cols=[sum(x) for x in zip(*rows)]
    return sum((obs-expct)**2/expct for row in rows
               for obs,c in zip(row,cols) if (expct:=sum(row)*c/n))

def chi_p3(x):
    return erfc(sqrt(x/2))+sqrt(2*x/pi)*exp(-x/2)

def fisher_2k(rows):
    cols=[sum(x) for x in zip(*rows)]
    r=sum(rows[1])
    obs_w=1
    for n,k in zip(cols,rows[1]): obs_w*=comb(n,k)
    def tail(i,k,w):
        if i==len(cols):
            return w if k==0 and w<=obs_w else 0
        left=sum(cols[i+1:])
        return sum(tail(i+1,k-x,w*comb(cols[i],x))
                   for x in range(max(0,k-left),min(cols[i],k)+1))
    return Q(tail(0,r,1),comb(sum(cols),r))

def percentages(rows):
    return [[100*x/sum(row) for x in row] for row in rows]

phenotypes=[[42,40,49,35],[32,25,42,25],[10,15,7,11]]
repair_candidates=[
    [[32,25,42,25],[10,15,7,11]],
    [[32,25,42,24],[10,15,7,11]],
    [[32,25,42,25],[10,15,7,10]],
]
rep_checks=[]
for rows in repair_candidates:
    stat=pearson(rows)
    rep_checks.append({
        "mixed_phenotype_n_by_stratum":[row[-1] for row in rows],
        "mixed_percent": [100*row[-1]/sum(row) for row in rows],
        "combined_mixed_n":sum(row[-1] for row in rows),
        "combined_mixed_percent":100*sum(row[-1] for row in rows)/sum(map(sum,rows)),
        "Pearson_df3":[stat,chi_p3(stat)],
        "fisher_freeman_halton_probability_ordered":float(fisher_2k(rows)),
    })

def ordinary_wald(h,lo,hi):
    s=log(hi/lo)/(2*1.96)
    return {"se":s,"p":erfc(abs(log(h)/s)/sqrt(2))}

def from_h_u(h,u):
    return erfc(1.96*abs(log(h))/log(u/h)/sqrt(2))

def upper_h_p(h,p):
    z=-NormalDist().inv_cdf(p/2)
    return h**(1-1.96/z)

clinical_binary={
    "clinical_phenotype_ADEM":{"rows_child_and_adult":[[20,27],[8,36]],"published_p":.012},
    "clinical_phenotype_TM":{"rows_child_and_adult":[[1,46],[13,31]],"published_p_upper_bound":.001},
}
for g in clinical_binary.values():
    rows=g["rows_child_and_adult"]
    yates_stat=(sum(map(sum,rows))*
                (max(0,abs(rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0])
                -sum(map(sum,rows))/2)**2)/
                (sum(rows[0])*sum(rows[1])*
                 (rows[0][0]+rows[1][0])*(rows[0][1]+rows[1][1])))
    g.update(fisher_p=float(fisher_2k(rows)),pearson_p=erfc(sqrt(pearson(rows)/2)),
             yates_p=erfc(sqrt(yates_stat/2)), rates_percent=[100*row[0]/sum(row) for row in rows])

sun_h_min,sun_h_max=.0005,.0015
sun_u_min,sun_u_max=.325,.335
sun_p_min,sun_p_max=.0005,.0015
sun_p=[from_h_u(h,u) for h in [sun_h_min,sun_h_max] for u in [sun_u_min,sun_u_max]]
sun_u=[upper_h_p(h,p) for h in [sun_h_min,sun_h_max] for p in [sun_p_min,sun_p_max]]
assert min(sun_p)>sun_p_max and max(sun_u)<sun_u_min
reports={
    "wang":{
        "phenotype_column_sums":[sum(row) for row in phenotypes],
        "phenotype_percent_from_own_column":percentages(phenotypes),
        "phenotype_n_pooled_from_EDSS_columns":[sum(x) for x in zip(*phenotypes[1:])],
        "phenotype_n_reported_overall":phenotypes[0],
        "phenotype_fisher_and_pearson_for_printed_strata_and_single_count_repairs":rep_checks,
        "article_registry_extract_and_analytic_cohort": [302,173],
        "ordinary_first_relapse_observed_fraction":107/173,
        "ordinary_disability_observed_fraction":45/173,
        "complete_case_primary_and_sensitivity":{"n_relapse_main":97,
            "n_disability_main":97,"n_disability_main_events":24,
            "n_disability_sensitivity":61,"n_disability_sensitivity_events":18,
            "n_disability_BMI_main":92,"n_disability_BMI_main_events":24},
        "ordinary_Wald_disability_smoking_reference":ordinary_wald(2.57,1.054,6.267),
    },
    "sun":{
        "clinical_first_phenotypes_counts_and_public_positives":clinical_binary,
        "three_ordinary_log_Wald_positive_controls":{
            "visual_impairment":ordinary_wald(4.215,1.236,14.377),
            "discharge_EDSS":ordinary_wald(5.05,1.27,20.07),
            "attack_count":ordinary_wald(9.235,1.352,63.10),
        },
        "third_covariate_in_long_term_model":{
            "printed_log_Wald_p_from_h_point_and_upper":from_h_u(.001,.33),
            "all_outward_rounded_point_and_upper_implied_p":[min(sun_p),max(sun_p)],
            "all_outward_rounded_point_and_p_implied_upper":[min(sun_u),max(sun_u)]
        }
    }
}
print(json.dumps(reports,ensure_ascii=False,sort_keys=True,indent=2))
