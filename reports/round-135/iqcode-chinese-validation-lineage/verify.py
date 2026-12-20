#!/usr/bin/env python3
"""Compute rounded-aggregate identities, using only the attached transcriptions."""
import json
import math
from decimal import Decimal
from pathlib import Path

raw=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
D=lambda x: Decimal(str(x))
LI=raw["li2012"]
DING=raw["ding2018"]


def hits(printed,n,half_step,min_score=0,max_score=1):
    p,h=D(printed),D(half_step)
    # Closed endpoints deliberately allow either convention for exact half ties.
    lo=max(min_score*n,math.ceil((p-h)*n))
    hi=min(max_score*n,math.floor((p+h)*n))
    return list(range(lo,hi+1))


def ratio_grid(rows):
    return {row[0]:{"sensitivity_numerators":hits(row[2],LI["n"][row[0]],.0005),
                    "specificity_numerators":hits(row[3],LI["n"]["nc"],.0005)}
            for row in rows}


def li_metrics():
    n=LI["n"]
    nc=n["nc"]
    iq,mm=ratio_grid(LI["iqcode"]),ratio_grid(LI["mmse"])
    assert n["mci_fn"]+n["mci_fi"]==n["mci_total"]
    all_tp,=iq["mci_total"]["sensitivity_numerators"]
    fn_tp,=iq["mci_fn"]["sensitivity_numerators"]
    mm_tp=mm["mci_fn"]["sensitivity_numerators"][0]+mm["mci_fi"]["sensitivity_numerators"][0]
    feasible_mci_fn=[]
    for a in range(1,n["mci_fn"]+1):
        for tp in hits(.900,a,.0005):
            for b in range(0,n["mci_fi"]+1):
                target=hits(.979,a+b,.0005)
                if any(0<=k-tp<=b for k in target):
                    feasible_mci_fn.append(a)
                    break
    g=raw["cma2025"]
    other=raw["bmjopen2024"]
    reference=LI["iqcode"][0]
    return {"iqcode_counts_if_full":iq,"mmse_counts_if_full":mm,
            "positive_required_in_mci_fi_if_fixed_iqcode_threshold":all_tp-fn_tp,
            "positive_mci_fi_available":n["mci_fi"],
            "iqcode_same_threshold_max_sensitivity_from_full_subgroup":(fn_tp+n["mci_fi"])/n["mci_total"],
            "max_effective_mci_fn_if_smaller_samples_and_same_threshold_allowed":max(feasible_mci_fn,default=None),
            "mmse_sum_tp_positive_control":mm_tp,
            "mmse_recomputed_all_sensitivity":mm_tp/n["mci_total"],
            "reference_2025_pp_delta_vs_study_all_mci":[float((D(x)-D(y))*100) for x,y in zip((g["se"],g["sp"]),reference[2:])],
            "reference_2024_exact_concordance":[other["threshold"],other["se"],other["sp"]]==reference[1:]}


def anova(n,mean,sd):
    N=sum(n);k=len(n)
    center=sum(a*m for a,m in zip(n,mean))/N
    ssb=sum(a*(m-center)**2 for a,m in zip(n,mean))
    ssw=sum((a-1)*s**2 for a,s in zip(n,sd))
    return (ssb/(k-1))/(ssw/(N-k))


def F_range(n,mean,sd,half=.005):
    N=sum(n);k=len(n)
    def f(direction):
        # Identity SSB = sum_{i<j} n_i n_j (mu_i-mu_j)^2 / N.
        # Bounding each pair independently gives an outer interval.
        b=sum(n[i]*n[j]*max(0.,abs(mean[i]-mean[j])+direction*2*half)**2
              for i in range(k) for j in range(i+1,k))/N
        w=sum((p-1)*(s-direction*half)**2 for p,s in zip(n,sd))
        return (b/(k-1))/(w/(N-k))
    return [f(-1), f(1)]


def p_f_2(F,df2):
    return (df2/(df2+2*F))**(df2/2)


def ding_metrics():
    n=DING["n"];tab=DING["table3"];groups=DING["groups"]
    assert sum(n)==394 and len(tab)==17
    item_range=DING["item_range"]
    bands={}
    for j,name in enumerate(groups):
        nn=n[j]
        printed=[row[2*j] for row in tab[:-1]]
        eig=[hits(p,nn,.005,*item_range) for p in printed]
        total=hits(tab[-1][2*j],nn,.005,16*item_range[0],16*item_range[1])
        prose=hits(DING["prose_total_mean"][j],nn,.005,16*item_range[0],16*item_range[1])
        assert all(eig) and total and prose
        low=sum(x[0] for x in eig);high=sum(x[-1] for x in eig)
        addition=sum(D(x) for x in printed)
        mean_total=D(tab[-1][2*j])
        broad_sum=[addition-D(.080),addition+D(.080)]
        broad_total=[mean_total-D(.005),mean_total+D(.005)]
        bands[name]={"item_mean_sum_print_centers":float(addition),
                     "item_mean_sum_continuous_band":list(map(float,broad_sum)),
                     "total_mean_continuous_band":list(map(float,broad_total)),
                     "continuous_bands_overlap":max(broad_sum[0],broad_total[0])<=min(broad_sum[1],broad_total[1]),
                     "integer_sum_of_item_points_outer_bounds":[low,high],
                     "minimum_gap_in_point_totals":min(max(low-x,x-high,0) for x in total),
                     "table_total_integer_candidates":total,
                     "prose_total_integer_candidates":prose}
    f_by_row=[]
    for row in tab:
        mean,sd=row[:6:2],row[1:6:2]
        interval=F_range(n,mean,sd)
        f_by_row.append({"printed":row[6],"recomputed_at_print_centers":anova(n,mean,sd),
                         "rounding_outer_F_band":interval,
                         "compatible_with_printed_F":interval[0]-.0005<=row[6]<=interval[1]+.0005})
    thresholds={}
    for i,row in enumerate(DING["threshold_rows"]):
        subsets=n[i:i+2]
        thresholds[row[0]]={"cutoff_sum":row[1],"cutoff_16_item_mean_equivalent":row[1]/16,
                            "sensitivity_full_numerators":{str(m):hits(row[2],m,.0005) for m in subsets},
                            "specificity_full_numerators":{str(m):hits(row[3],m,.0005) for m in subsets}}
    male=DING["table1_male_count"]
    r=[x/m for x,m in zip(male,n)]
    s=[math.sqrt(m*p*(1-p)/(m-1)) for m,p in zip(n,r)]
    f=anova(n,r,s)
    return {"point_sum_by_group":bands,"F_rows_order_items_1_to_16_then_total":f_by_row,
            "item3_p_from_reported_F":p_f_2(tab[2][6],sum(n)-3),
            "ROC_integer_threshold_checks":thresholds,
            "positive_controls":{"F_rows_items_compatible":sum(row["compatible_with_printed_F"] for row in f_by_row[:-1]),
                                 "table1_binary_sex_F":f,"table1_binary_sex_F_p":p_f_2(f,sum(n)-3),
                                 "table1_male_female_sum":[sum(male),sum(DING["table1_female_count"])],
                                 "table1_weighted_age":sum(x*m for x,m in zip(DING["table1_age_mean"],n))/sum(n)}}


z=raw["cochrane2021"]
print(json.dumps({"li2012_and_transmission":li_metrics(),
                  "ding2018_by_CDR":ding_metrics(),
                  "cochrane2021_language_comparison":{
                      "point_inside_interval":{k:v[0]<=z["sp_point"]<=v[1] for k,v in z["sp_ci"].items()},
                      "en_and_zh_hant_identical_interval":z["sp_ci"]["english"]==z["sp_ci"]["traditional"],
                      "printed_positive_likelihood_ratios":z["plr_print"]}},
                 indent=2,sort_keys=True))
