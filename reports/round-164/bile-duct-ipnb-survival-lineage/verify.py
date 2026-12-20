#!/usr/bin/env python3
"""Recompute R164 publication aggregate checks; Python standard library."""
import json
from fractions import Fraction as F
from math import comb, erfc, exp, sqrt


def candidates(rate, max_n):
    """Enumeration of k/n consistent with one decimal percentage."""
    return [(k,n) for n in range(1,max_n+1) for k in range(n+1)
            if (2*rate-1)*n <= 2000*k < (2*rate+1)*n]


def fisher_fixed(dims, cells):
    total = sum(cells)
    cutoff = 1
    for m,k in zip(dims,cells):
        cutoff *= comb(m,k)
    weight = 0
    def walk(i,left,prod):
        nonlocal weight
        if i == len(dims):
            if left == 0 and prod <= cutoff:
                weight += prod
            return
        for k in range(min(dims[i],left)+1):
            walk(i+1,left-k,prod*comb(dims[i],k))
    walk(0,total,1)
    return F(weight,comb(sum(dims),total))


def two_by_two(a,b,c,d):
    n = a+b+c+d
    delta = abs(a*d-b*c)
    den = (a+b)*(c+d)*(a+c)*(b+d)
    x = n*delta**2/den
    y = n*max(0,delta-n/2)**2/den
    return {"counts":[[a,b],[c,d]],"n":n,
            "pearson_chi_square":x,"pearson_p":erfc(sqrt(x/2)),
            "yates_chi_square":y,"yates_p":erfc(sqrt(y/2)),
            "fisher_two_sided_p":float(fisher_fixed([a+b,c+d],[a,c]))}


month_upper = F(71,2)
surv_lower = F(1065,2000)
clock = {
    "included_followed_deaths":[16,15,4],
    "os_median_months_both_languages":35,
    "nearest_whole_month_median_upper_open":float(month_upper),
    "last_displayed_os_month":36,
    "survival_pct_printed_at_36_months":53.3,
    "survival_pct_rounding_cell_lower":100*float(surv_lower),
    "minimum_gap_above_standard_median_threshold_percentage_points":float(100*(surv_lower-F(1,2))),
    "bilingual_recurrence_or_pfs_cis":{"CN":[23,39],"EN":[33,47],"shared_median_months":31},
    "english_point_below_printed_lower_months":33-31,
    "common_os_ci_months":[23,47],
    "published_time_direction_control_2023":{"median":58,"S60_pct":49.8},
    "within_article_recurrence_24_and_36_pct":[40.0,73.3]
}
assert month_upper < 36 and surv_lower > F(1,2)

groups = [candidates(r,n) for r,n in zip([100,435,526],[20,23,19])]
solutions = [(a,b,c) for a in groups[0] for b in groups[1] for c in groups[2]
             if a[0]+b[0]+c[0] == 22]
assert solutions == [((2,20),(10,23),(10,19))]
pos,group_n = zip(*solutions[0])
overall = sum(pos)/sum(group_n)
chi = sum((x-n*overall)**2/(n*overall*(1-overall)) for x,n in zip(pos,group_n))
marker = {"groups":groups,"solutions_with_22_total":solutions,
          "published_p_abstract":.009,"published_p_results":.017,
          "global_exact_p":float(fisher_fixed(group_n,pos)),
          "global_pearson_p":exp(-chi/2),"global_pearson_chi_square":chi,
          "exploratory_pooled_vs_low_fisher_p":float(fisher_fixed([20,42],[2,20]))}
assert round(marker["global_exact_p"],3)==.009 and round(marker["global_pearson_p"],3)==.013

rows = {}
for name, cells, printed in [("weight_loss",(18,55,12,9),5.429),
                             ("invasive_disease",(10,38,20,26),5.692),
                             ("CA125",(15,36,7,5),5.640)]:
    rows[name]=two_by_two(*cells)
    rows[name]["printed_chi_square"]=printed
    rows[name]["df1_p_from_printed_chi_square"]=erfc(sqrt(printed/2))
assert rows["CA125"]["n"]==63 and rows["invasive_disease"]["n"]==94
lou=two_by_two(13,2,16,15)
assert round(lou["pearson_chi_square"],3)==5.331 and round(lou["pearson_p"],3)==.021

a,b = (15,33,46),(20,23,19)
scheme = {"liang_and_fang_low_high_invasive":[a,b],
          "nominal_malignant_pct":[100*a[2]/sum(a),100*(b[1]+b[2])/sum(b)],
          "standard_invasive_only_pct":[100*a[2]/sum(a),100*b[2]/sum(b)],
          "standard_high_plus_invasive_pct":[100*(a[1]+a[2])/sum(a),100*(b[1]+b[2])/sum(b)],
          "kubota_pathology_bands":[53,23,43],"kubota_survival_analysis_n":105,
          "kubota_all_M_IPNB_5y_survival_pct":84.0,
          "fang_high_plus_invasive_5y_survival_pct":41.4}
assert scheme["nominal_malignant_pct"][0] < scheme["nominal_malignant_pct"][1]
assert scheme["standard_invasive_only_pct"][0] > scheme["standard_invasive_only_pct"][1]

print(json.dumps({"xin_km_and_bilingual":clock,"fang_marker_p":marker,
                  "liang_end_status_tables":rows,"lou_positive_control":lou,
                  "group_definition_and_quote_lineage":scheme},sort_keys=True,indent=2))
