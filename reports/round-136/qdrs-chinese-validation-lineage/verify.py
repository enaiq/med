#!/usr/bin/env python3
"""Recheck C-QDRS article aggregates without records, internet, or external packages."""
import json
import math
from pathlib import Path

R=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
SU=R["su2025"]
GAL=R["galvin2015"]


def interval(x,w):
    return [x-w,x+w]


def intersect(x,y):
    return max(x[0],y[0]) <= min(x[1],y[1])+1e-12


def alpha_derived_sd(group):
    k,a,d=[group[x] for x in ("k","a","d")]
    def coeff(i,t):
        return 1-(a[i]+t*.0005)*(k[i]-1)/k[i]
    varlo=sum((d[i]-.05)**2*coeff(i,1) for i in (0,1))
    varhi=sum((d[i]+.05)**2*coeff(i,-1) for i in (0,1))
    varmid=sum(d[i]**2*coeff(i,0) for i in (0,1))
    return {"bound":[math.sqrt(varlo/coeff(2,-1)),math.sqrt(varhi/coeff(2,1))],
            "from_printed_centers":math.sqrt(varmid/coeff(2,0)),
            "minimum_possible_alpha_with_printed_total_sd":
                k[2]/(k[2]-1)*(1-varhi/(d[2]-.05)**2)}


def partition_checks(group):
    means,sds,maxima=[group[x] for x in ("m","d","u")]
    mean_sum_wide=interval(means[0]+means[1],.10)
    mean_total_wide=interval(means[2],.05)
    upper_sd=sds[0]+sds[1]+.10
    printed_sd=interval(sds[2],.05)
    return {"observed_domain_maximum_sum":sum(maxima[:2]),"observed_total_maximum":maxima[2],
            "observed_maximum_feasible":maxima[2]<=sum(maxima[:2]),
            "domain_sum_mean_band":mean_sum_wide,"total_mean_band":mean_total_wide,
            "mean_bands_overlap":intersect(mean_sum_wide,mean_total_wide),
            "triangle_max_sd":upper_sd,"published_total_sd_band":printed_sd,
            "triangle_compatible":upper_sd+1e-12>=printed_sd[0],
            "ordinary_alpha_implied_sd":alpha_derived_sd(group)}


def groups():
    n=SU["table1_n"]
    N=sum(n)
    out={}
    for label,values in SU["table1_whole_and_four_means"].items():
        m=values[0]
        weighted=math.fsum(k*x for k,x in zip(n,values[1:]))/N
        a,b=interval(weighted,.05),interval(m,.05)
        out[label]={"pooled_display_center":weighted,"pooled_band":a,"whole_display_band":b,"overlap":intersect(a,b)}
    d=SU["table1_domain_mean_sd"]
    vertical={}
    for i,k in enumerate(["all"]+SU["table1_groups"]):
        c,b,t=[d[x][i] for x in ("cognitive","behavioral","total")]
        m1=interval(c[0]+b[0],.10)
        m2=interval(t[0],.05)
        vertical[k]={"mean_bands_overlap":intersect(m1,m2),"domain_sum_mean_band":m1,"total_mean_band":m2,
                     "SD_triangle_upper":c[1]+b[1]+.10,"Printed_total_SD_lower":t[1]-.05}
    return {"weighted_groups_vs_whole":out,"four_groups_sum":N,
            "weighted_mean_nonoverlap_count":sum(not a["overlap"] for a in out.values()),
            "vertical_within_group_QDRS":vertical,
            "women_all_as_printed":SU["table1_female_total"],
            "women_by_group_sum":sum(SU["table1_females"]),
            "women_in_efa_cfa_sum":SU["structural_validity"]["efa_female"]+SU["structural_validity"]["cfa_female"],
            "smoking_count_sum":sum(SU["table1_smoking"]),
            "smoking_count_printed":SU["table1_smoking_total"]}


def cfa():
    c=SU["structural_validity"]
    n,r,e=c["cfa_n"],c["cfa_chi_sq_per_df"],c["cfa_rmsea"]
    r0,r1=interval(r,.005)
    e0,e1=interval(e,.0005)
    pen=lambda n,minus:[math.sqrt((x-1)/(n-minus)) for x in (r0,r1)]
    lo=(r0-1)/(e1**2)
    hi=(r1-1)/(e0**2)
    return {"n_as_printed":n,"RMSEA_at_n_minus1":math.sqrt((r-1)/(n-1)),
            "RMSEA_n_minus1_rounding_band":pen(n,1),"RMSEA_n_rounding_band":pen(n,0),
            "printed_RMSEA_rounding_band":[e0,e1],
            "N_integer_range_if_standard_n_minus1":[math.ceil(lo+1),math.floor(hi+1)],
            "N_integer_range_if_standard_n":[math.ceil(lo),math.floor(hi)],
            "RMSEA_if_full_366_from_printed_ratio":math.sqrt((r-1)/(SU["n"]-1)),
            "EFA_cumulative_variance_pct_from_two_eigenvalues":sum(c["efa_printed_eigenvalues"])*10}


# For integer a,b, Beta(a,b) cdf at x is the binomial upper tail with
# n=a+b-1, threshold a. Only aggregate printed points enter this search.
LogF=[math.lgamma(i+1) for i in range(SU["n"]+1)]


def beta_cdf(x,a,b):
    if x<=0: return 0.
    if x>=1: return 1.
    n=a+b-1
    u,v=math.log(x),math.log1p(-x)
    return math.fsum(math.exp(LogF[n]-LogF[j]-LogF[n-j]+j*u+(n-j)*v) for j in range(a,n+1))


def beta_ppf(p,a,b):
    lo,hi=0.,1.
    for _ in range(55):
        m=(lo+hi)/2
        if beta_cdf(m,a,b)<p:lo=m
        else:hi=m
    return (lo+hi)/2


def grid(row, N):
    x,low,high=[e/100 for e in row]
    hw=.0005+1e-12
    out=[]
    for n in range(1,N+1):
        for k in range(max(1,math.ceil((x-hw)*n)),min(n-1,math.floor((x+hw)*n))+1):
            lower_ok=beta_cdf(low-hw,k,n-k+1)<=.025<=beta_cdf(low+hw,k,n-k+1)
            upper_ok=beta_cdf(high-hw,k+1,n-k)<=.975<=beta_cdf(high+hw,k+1,n-k)
            if lower_ok and upper_ok:
                out.append({"numerator":k,"denominator":n,"rate_pct":100*k/n,
                           "CI_pct":[100*beta_ppf(.025,k,n-k+1),100*beta_ppf(.975,k+1,n-k)]})
    return out


def roc():
    N=SU["n"]
    n=dict(zip(SU["table1_groups"],SU["table1_n"]))
    combos={}
    for (group,inst,se,sp),auc in zip(SU["table5"],SU["roc_auc"]):
        a,b=grid(se,N),grid(sp,N)
        combos[f"{group} / {inst}"]={"printed_Se":se,"printed_Sp":sp,"AUC_as_printed":auc,
                                    "Se_CP_matches":a,"Sp_CP_matches":b}
    count=sum(bool(row[key]) for row in combos.values() for key in ("Se_CP_matches","Sp_CP_matches"))
    known_models={
        "obj-SCD_vs_NC":[n["obj-SCD"],n["NC"]],
        "MCI_vs_NC":[n["MCI"],n["NC"]],
        "MCI_or_AD_vs_NC_or_obj-SCD":[n["MCI"]+n["AD"],n["NC"]+n["obj-SCD"]],
        "AD_vs_all_others":[n["AD"],N-n["AD"]]}
    obj_q=combos["obj-SCD / C-QDRS"];obj_a=combos["obj-SCD / ACE-III"]
    pa=min(max(k["denominator"] for k in obj_q["Se_CP_matches"]),max(k["denominator"] for k in obj_a["Se_CP_matches"]))
    pb=min(max(k["denominator"] for k in obj_q["Sp_CP_matches"]),max(k["denominator"] for k in obj_a["Sp_CP_matches"]))
    return {"compatible_CP_cells_out_of_18":count,
            "denominator_search_range":[1,N],"table5":combos,
            "alternative_margins_from_complete_table1":known_models,
            "conditional_obj_SCD_C_QDRS_and_ACE_III_max_common_sizes":[pa,pb]}


p=SU["item_partitions"]
assert sorted(p["cognitive"]+p["behavioral"])==list(range(1,11))
assert len(p["cognitive"])==SU["table2"]["k"][0] and len(p["behavioral"])==SU["table2"]["k"][1]
assert sum(GAL["table2_cdr_col_n"])==GAL["n"]
print(json.dumps({"subdomains_and_total_Su":partition_checks(SU["table2"]),
                  "Galvin_same_structure_positive_control":partition_checks(GAL["table5"]),
                  "Su_Table1_completeness_tests":groups(),"Su_CFA_RMSEA":cfa(),"Su_Table5_ROC":roc()},
                 indent=2,sort_keys=True))
