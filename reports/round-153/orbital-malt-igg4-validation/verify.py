#!/usr/bin/env python3
"""Offline replay of printed aggregates and synthetic ordered-score tests."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil, erfc, log, sqrt
import json


def rounded(x, shown, digits):
    """Nearest positive rounding, lower half included, upper excluded."""
    step = F(1,2*10**digits)
    return F(shown)-step <= F(x) < F(shown)+step


def possible(n, pct):
    return [k for k in range(n+1) if rounded(F(100*k,n),pct,1)]


def percentage(n,k):
    return float(F(100*k,n))


def logistic_width(odds, lower, upper):
    # Let conditional information be n/16 or lower for a unit-scaled 0/1 covariate.
    o,lo,hi=map(F,(odds,lower,upper))
    h=F(1,2000)
    z=1.959963984540054
    w=log(float((hi+h)/(lo-h)))
    max_se=w/(2*z)
    needed=ceil((4/max_se)**2)
    cent_lo=sqrt(float((lo-h)*(hi-h)))
    cent_hi=sqrt(float((lo+h)*(hi+h)))
    assert cent_hi<float(o-h) or cent_lo>float(o+h)
    assert needed>233
    return {
       "printed_OR": float(o),"printed_95_CI":[float(lo),float(hi)],
       "max_log_Wald_SE_at_rounded_endpoints": max_se,
       "max_log_CI_width_at_rounded_endpoints": w,
       "minimum_unit_weight_sample_n": needed,
       "geometric_center_interval_at_rounded_endpoints":[cent_lo,cent_hi],
       "min_SE_with_n158":4/sqrt(158), "min_SE_with_n233":4/sqrt(233)
    }


def f1_bound(shown_accuracy, shown_sensitivity, shown_specificity, shown_f1):
    a, s, c, f = map(F,(shown_accuracy,shown_sensitivity,shown_specificity,shown_f1))
    d = F(1,2000)
    a0,a1,s0,s1,c0,c1 = a-d,a+d,s-d,s+d,c-d,c+d
    assert s1 < a0 and a1 < c0
    # p increases with specificity and sensitivity and decreases with accuracy.
    p0,p1 = (c0-a1)/(c0-s0),(c1-a0)/(c1-s1)
    errs_hi = 1-a0
    tp2,tn2 = 2*s0*p0,2*c0*(1-p1)
    lower_pos,lower_neg = tp2/(tp2+errs_hi),tn2/(tn2+errs_hi)
    assert min(lower_pos,lower_neg,a0) > f+d
    return {
        "compatible_prevalence_interval": [float(p0),float(p1)],
        "compatible_prevalence_exact": [str(p0),str(p1)],
        "conservative_lower_bound_binary_positive": float(lower_pos),
        "conservative_lower_bound_binary_negative": float(lower_neg),
        "conservative_lower_bound_macro_or_support_weighted_F1": float(min(lower_pos,lower_neg)),
        "conservative_lower_bound_micro_equal_accuracy": float(a0),
        "upper_rounding_edge_reported_F1": float(f+d),
    }


def feasible_discordance(m,n,auc):
    return [d for d in range(2*m*n+1) if rounded(1-F(d,2*m*n),auc,3)]


def min_costs(m,n,lo,hi):
    """Exact minima over all score orders including arbitrary cross-class ties.

    State (p,q,d) summarizes scores already processed, high to low:
    p positives, q negatives, d half-loss units charged to positive rows.
    A new equal-score bucket (a,b) costs a(2q+b) half-loss units,
    row placement 2q+b repeated a times and column placement
    2(m-p)-a repeated b times. Pure buckets can be split into singletons.
    """
    L = hi+1
    W = (n+1)*L
    c = [None]*((m+1)*W)
    c[0]=0
    A,B = m*(n-1), n*(m-1)
    for p in range(m+1):
        rem=m-p
        row=p*W
        from_d=max(0,lo-2*n*rem)
        for q in range(n+1):
            upto=hi-2*q*rem
            if from_d>upto:
                continue
            col=row+q*L
            pp=2*q
            maxneg=n-q
            for d in range(from_d,upto+1):
                prior=c[col+d]
                if prior is None:
                    continue
                if rem and d+pp<=hi:
                    idx=col+W+d+pp
                    new=prior+A*pp*pp
                    if c[idx] is None or new<c[idx]:
                        c[idx]=new
                if maxneg and d+2*(q+1)*rem<=hi:
                    idx=col+L+d
                    new=prior+B*(2*rem)**2
                    if c[idx] is None or new<c[idx]:
                        c[idx]=new
                spare=hi-d-pp*rem
                if not spare or not maxneg:
                    continue
                for a in range(1,rem+1):
                    neg_half=2*rem-a
                    max_b=min(maxneg,spare//neg_half)
                    rowa=col+a*W+d
                    for b in range(1,max_b+1):
                        pos_half=pp+b
                        idx=rowa+b*L+a*pos_half
                        new=prior+A*a*pos_half*pos_half+B*b*neg_half*neg_half
                        if c[idx] is None or new<c[idx]:
                            c[idx]=new
    return {d:c[m*W+n*L+d] for d in range(lo,hi+1)}


def brute(m,n):
    """Independent small-pool check using pairwise wins/losses for every rank vector."""
    out={}
    ranks=range(m+n)
    for ps, ns in product(combinations_with_replacement(ranks,m),
                          combinations_with_replacement(ranks,n)):
        losses=[[2*(k>j)+(k==j) for k in ns] for j in ps]
        row,col=list(map(sum,losses)),list(map(sum,zip(*losses)))
        d=sum(row)
        v=m*(n-1)*sum(x*x for x in row)+n*(m-1)*sum(x*x for x in col)
        if d not in out or v<out[d]:
            out[d]=v
    return out


def auc_bounds(m,n,auc,printed_lo,printed_hi):
    d_all=feasible_discordance(m,n,auc)
    best=min_costs(m,n,min(d_all),max(d_all))
    rows=[]
    for d in d_all:
        v=best[d]
        var=F(v-(m+n-2)*d*d,4*m*m*n*n*(m-1)*(n-1))
        rows.append({
            "half_loss_units":d,
            "empirical_AUC":float(1-F(d,2*m*n)),
            "min_cost":v,
            "min_DeLong_variance":float(var),
            "min_symmetric_total_width":3.92*sqrt(float(var))
        })
    width=min(t["min_symmetric_total_width"] for t in rows)
    max_print_width=F(printed_hi)-F(printed_lo)+F(1,1000)
    assert width>max_print_width
    return {"m":m,"n":n,"printed_AUC":float(auc),
            "printed_95_CI":[float(printed_lo),float(printed_hi)],
            "max_width_accounting_for_print_rounding":float(max_print_width),
            "minimum_width_any_compatible_order_and_ties":width,
            "all_compatible_half_loss_units":rows}


# Published center/tumor counts (Chinese publisher abstract; Springer's Results).
china=((70,88),(32,43))  # (IgG4-ROD, MALT)
bmc=((48,102),(20,44))
overlap=[sum(min(i,j) for i,j in zip(x,y)) for x,y in zip(china,bmc)]
assert overlap==[136,63]
max_overlap=sum(overlap)
china_all=tuple(map(sum,zip(*china)))
bmc_all=tuple(map(sum,zip(*bmc)))
max_same_class=sum(min(i,j) for i,j in zip(china_all,bmc_all))
assert max_same_class==max_overlap==199
assert sum(map(sum,bmc))-max_overlap==15 and sum(map(sum,china))-max_overlap==34
# Published T2 core and adjacent margin-rate denominator controls.
t2={"IgG4":{"percent":"85.3","training":48,"pooled":68},
    "MALT":{"percent":"15.1","training":102,"pooled":146}}
margin={"IgG4":{"percent":"45.8","training":48,"pooled":68},
        "MALT":{"percent":"78.4","training":102,"pooled":146}}
for v in (t2, margin):
    for x in v.values():
        for src in ("training","pooled"):
            x[src+"_solution"] = possible(x[src],x["percent"])
assert [v["pooled_solution"] for v in t2.values()]==[[58],[22]]
assert [v["training_solution"] for v in t2.values()]==[[],[]]
assert [v["training_solution"] for v in margin.values()]==[[22],[80]]
assert [v["pooled_solution"] for v in margin.values()]==[[],[]]
# Readers' agreement: both class-wise counts reconcile, pooled prose percentage tested.
assert 14+32==46 and 20+44==64
assert possible(20,"70.0")==[14] and possible(44,"72.7")==[32]
assert not possible(64,"72.3")
# Point accuracy anchors in external Results for FR, PLN and ILN, and training SVM.
accuracy_rows=[(64, "88.6"),(64,"83.0"),(64,"69.0"),(150,"91.8")]
assert not any(possible(n,x) for n,x in accuracy_rows)
for m,n in ((2,4),(3,3)):
    brute_min=brute(m,n)
    assert min_costs(m,n,0,2*m*n)==brute_min
# Validation only; each normal-interval comparison uses ordinary sample-level DeLong.
china_auc = [auc_bounds(32,43,*x) for x in [
    (".733",".675",".791"),(".823",".762",".884"),(".924",".902",".958")
]]
assert min_costs(32,43,208,210)==min_costs(43,32,208,210)
# Exact selected comparisons as a positive control for printed Z/P correspondence.
zvals=[3.92,2.87,3.25,2.46]
pvals=[erfc(z/sqrt(2)) for z in zvals]
assert pvals[0]<.001
assert all(rounded(str(p), str(s),3)
           for p,s in zip(pvals[1:],(.004,.001,.014)))
# BMC conventional versus ILN reports the reverse point direction from prose.
assert F(".710")<F(".731")
# Separate published logistic binary-covariate precision checks.
cn_or=[logistic_width(*row) for row in [("1.983","1.166","2.843"),("1.246","1.079","1.764")]]
assert [x["minimum_unit_weight_sample_n"] for x in cn_or]==[310,1015]

out={
  "center_and_class_overlap_bound": {
      "china_training_and_external":china,"bmc_training_and_external":bmc,
      "max_same_class_intersection_pool":max_same_class,
      "max_same_center_same_class_intersection_by_cohort_if_centers_align":overlap,
      "max_same_center_same_class_intersection_total_if_centers_align":max_overlap,
      "min_bmc_unpaired_same_center_same_class":15,"min_china_unpaired_same_center_same_class":34
  },
  "bmc_low_signal_T2_core_and_margin_rate_checks": {"T2_core":t2,"margin":margin},
  "bmc_reader_agreement_rate_checks": {
      "IgG4":percentage(20,14),"MALT":percentage(44,32),"overall":percentage(64,46),
      "overall_printed":72.3, "count_compatible_with_overall_printed_at_64":possible(64,"72.3")
  },
  "bmc_accuracy_cases_under_single_case_level_threshold": [
     {"n":n,"reported_percent":x,"integer_correct_candidates":possible(n,x)}
     for n,x in accuracy_rows
  ],
  "bmc_f1_confusion_matrix_consistency": {
    "FR_RAD":f1_bound(".886",".874",".898",".854"),
    "ILN_RAD":f1_bound(".690",".660",".720",".581")
  },
  "bmc_fr_rad_accuracy_using_printed_Se_Sp": {
    "unweighted_Se_Sp_mean":float((F(".874")+F(".898"))/2),
    "IgG4_positive_20_of_64":float(F(20,64)*F(".874")+F(44,64)*F(".898")),
    "MALT_positive_44_of_64":float(F(44,64)*F(".874")+F(20,64)*F(".898"))
  },
  "bmc_ILN_minus_conventional_external_AUC":float(F(".710")-F(".731")),
  "bmc_external_PR_AUC_SVM_fusion": {
       "point":.872, "model_performance_paragraph_interval":[.792,.929],
       "region_and_reader_paragraphs_interval":[.820,.924]
  },
  "china_logistic_OR_Wald_precision_bounds_if_unit_binary":{
       "bilateral_orbital_involvement":cn_or[0],"extraocular_muscle_involvement":cn_or[1]
  },
  "china_external_linear_DeLong_bounds_with_arbitrary_ties":china_auc,
  "china_DeLong_Z_two_sided_positive_control": {"Z":zvals,"P":pvals},
  "dynamic_programming_independent_controls": {
       "exact_minima_agree_with_small_bruteforce_n2_n4_and_n3_n3":True,
       "external_n32_n43_minima_invariant_to_class_exchange_AUC_924":True
  }
}
print(json.dumps(out,indent=2,sort_keys=True,ensure_ascii=False))
