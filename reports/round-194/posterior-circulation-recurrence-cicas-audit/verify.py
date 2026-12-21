#!/usr/bin/env python3
"""R194 offline cross-checks of published aggregate tables and endpoints."""

from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
from math import comb, erfc, exp, log, sqrt
import json


def chi1p(x):
    return erfc(sqrt(x/2))


def chisq(table):
    if not table:
        raise ValueError
    nr=len(table)
    nc=len(table[0])
    nn=sum(sum(z) for z in table)
    rows=[sum(z) for z in table]
    cols=[sum(table[i][j] for i in range(nr)) for j in range(nc)]
    return sum((table[i][j]*nn-rows[i]*cols[j])**2/(nn*rows[i]*cols[j])
               for i in range(nr) for j in range(nc) if rows[i] and cols[j])


def fisher(a,b,c,d):
    """Exact two-sided conditional Fisher with probability ordering."""
    n,r,k=a+b+c+d,a+b,a+c
    def w(x):
        return comb(k,x)*comb(n-k,r-x)
    w0=w(a)
    return float(Fraction(sum(w(x) for x in range(max(0,r-(n-k)),min(k,r)+1)
                              if w(x)<=w0),comb(n,r)))


def measure_2x2(k0,n0,k1,n1):
    a,b,c,d=k0,n0-k0,k1,n1-k1
    x=chisq([[a,b],[c,d]])
    n=a+b+c+d
    y=n*(max(0,abs(a*d-b*c)-n/2)**2)/((a+b)*(c+d)*(a+c)*(b+d))
    return {"counts":[[a,b],[c,d]],"pearson_chi2":x,"pearson_p":chi1p(x),
            "yates_p":chi1p(y),"fisher_p":fisher(a,b,c,d)}


def percent(k,n,places):
    return str((Decimal(k)*100/Decimal(n)).quantize(Decimal(10)**(-places),
                                                     rounding=ROUND_HALF_UP))


def n_for_rate(k,printed,n_max,places):
    return [n for n in range(max(1,k),n_max+1) if percent(k,n,places)==printed]


# Zhang et al., Brain and Behavior 2022, Table 3, 690 participants.
total, non_rec, rec=690,654,36
high_total, high_nr, high_rec_display=529,496,3
diff=high_total-high_nr
assert diff==33 and percent(diff,rec,1)=="91.7"
assert percent(high_rec_display,rec,1)=="8.3"
assert percent(high_total,total,1)=="76.7" and percent(high_nr,non_rec,1)=="75.8"
high_literal=measure_2x2(high_rec_display,rec,high_nr,non_rec)
high_closure=measure_2x2(diff,rec,high_nr,non_rec)
assert round(high_closure["pearson_p"],3)==.029
control_hypertension=measure_2x2(30,36,545,654)
control_chd=measure_2x2(4,36,57,654)
assert control_hypertension["pearson_p"]==1 and round(control_chd["yates_p"],3)==.848

# Frontiers in Neurology 2020, Tables 1 and 3.
n0,n1=120,98
pcoa=measure_2x2(35,n0,37,n1)
acoa=measure_2x2(60,n0,28,n1)
assert round(acoa["pearson_p"],4)==.0013
subtype_point=measure_2x2(13,17,21,25)
event_point=measure_2x2(17,n0,25,n1)
assert round(subtype_point["pearson_p"],3)==.542
assert round(event_point["pearson_p"],3)==.035
# Illustrate the alternative in which the row is only the combined count
# of two separate categories and the original test uses three categories.
pcoa_three_category_splits=0
pcoa_three_category_matches=0
for a_uni in range(36):
    for b_uni in range(38):
        a_bi,b_bi=35-a_uni,37-b_uni
        if a_uni+b_uni==0 or a_bi+b_bi==0:
            continue
        pcoa_three_category_splits+=1
        p=exp(-chisq([[85,a_uni,a_bi],[61,b_uni,b_bi]])/2)  # df=2
        if .01365<=p<.01375:
            pcoa_three_category_matches+=1
assert pcoa_three_category_splits==1366
acc_A,acc_B=116,91
m1=n_for_rate(acc_A,"99.2",n0,1)
m2=n_for_rate(acc_B,"94.8",n1,1)
assert m1==[] and m2==[96]
p_only=[]
for a in range(acc_A,n0+1):
    for b in range(acc_B,n1+1):
        if a+b==acc_A+acc_B:
            continue
        p=chi1p(chisq([[acc_A,a-acc_A],[acc_B,b-acc_B]]))
        if .0555<=p<.0565:
            p_only.append([a,b])
assert [117,96] in p_only
twice=str(Decimal(percent(116,117,2)).quantize(Decimal(".1"),rounding=ROUND_HALF_UP))
assert twice=="99.2"
mRS_partial=measure_2x2(116,117,91,96)
mRS_full=measure_2x2(116,120,91,98)

# Pu et al., Zhonghua Yi Xue Za Zhi 2018: common-reference coefficients.
# The following threshold is conditional on ordinary symmetric 95% log-Wald intervals
# and two coefficients from a single model against the printed common referent.
z95=1.959963984540054
h0,l0,u0=1.349,.311,5.851
h1,l1,u1=4.542,1.227,16.813
s0=log(u0/l0)/(2*z95)
s1=log(u1/l1)/(2*z95)
delta=log(h1/h0)
rho=(s0*s0+s1*s1-(delta/z95)**2)/(2*s0*s1)
assert 0<rho<1

r={
"cicas_2022_brain_behavior":{
    "overall_nonrecurrence_recurrence_n":[total,non_rec,rec],
    "printed_hyperlipidemia_counts":[high_total,high_nr,high_rec_display],
    "candidate_recurrent_count_from_additivity":diff,
    "candidate_percent":percent(diff,rec,1),
    "raw_count_percent":percent(high_rec_display,rec,1),
    "candidate_test_calculations":high_closure,"literal_test_calculations":high_literal,
    "hypertension_test_control":control_hypertension,"chd_yates_control":control_chd,
    "other_responsible_artery_vs_intracranial_vertebral_group_n":[518,172],
    "group_recurrence_counts":[15,21],"group_death_counts":[5,8],
    "group_recurrence_percent":[percent(15,518,1),percent(21,172,1)],
},
"independent_2020":{
    "reported_n":[n0,n1],
    "table1_pcoa_2x2":pcoa,"table1_acoa_2x2_control":acoa,
    "pcoa_3_category_valid_labeled_splits":pcoa_three_category_splits,
    "pcoa_3_category_p_rounding_matches":pcoa_three_category_matches,
    "table3_recurrence_2x2_control":event_point,
    "table3_subtype_2x2_control":subtype_point,
    "recurrence_total_exact_percent":float(Fraction(4200,218)),
    "mRS_integer_denominators_separate_one_step":[m1,m2],
    "mRS_denominator_pairs_that_round_pearson_p_056":p_only,
    "mRS_A_fraction_116_117_rounded_once":percent(116,117,1),
    "mRS_A_fraction_116_117_rounded_twice":twice,
    "mRS_by_hypothetical_117_96":mRS_partial,
    "mRS_by_full_declared_n_120_98":mRS_full,
    "days_to_recurrence_reported_q3":[393.5,397.5],
},
"cicas_2018_domestic":{
    "cohort_n":1637,"parts":[964,440,233],
    "deaths_and_stroke_recurrences_separate":[30,58],
    "published_death_anterior_and_posterior_hr_ci":[[h0,l0,u0],[h1,l1,u1]],
    "published_stroke_recurrence_hr_ci":[[1.663,.620,4.460],[2.464,.935,6.493]],
    "posterior_vs_anterior_ratio_conditionally_same_model":h1/h0,
    "posterior_vs_anterior_log_contrast":delta,
    "ci_based_s0_s1":[s0,s1],
    "coefficient_correlation_at_p_05_conditionally":rho,
    "direct_test_p_if_covariance_zero_for_reference_only":erfc(delta/sqrt(s0*s0+s1*s1)/sqrt(2)),
},
"cicas_2014_transmission":{
    "parent_group_n":2864,
    "primary_abstract_12_month_percent_by_stenosis":[3.27,3.82,5.16,7.27],
    "same_group_later_review_percent_by_stenosis":[3.34,3.82,5.16,7.40],
    "two_nonzero_differences_centipercent":[7,13],
}
}
print(json.dumps(r,indent=2,sort_keys=True))
