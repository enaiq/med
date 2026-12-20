#!/usr/bin/env python3
"""Recompute printed MS clinical aggregate comparisons; offline, stdlib only."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist
from math import comb, exp, log, log1p, lgamma, sqrt, erfc, ceil
import json

ROWS = [
    ("sex",16,6,.719,.397),("ethnicity",8,2,0,1),("SPMS",10,5,0,.985),
    ("onset_weakness",16,8,3.095,.079),("onset_sensory",29,3,3.075,.080),
    ("onset_vision",13,3,0,1),("onset_ataxia",5,1,0,1),("onset_other",5,3,.568,.451),
    ("periventricular",52,15,.093,.761),("spinal",45,11,.161,.688),
    ("infratentorial",19,2,1.368,.242),("cortical",17,3,.185,.667),("optic",3,1,0,1),
    ("EDSS_pyramidal",31,12,2.529,.112),("EDSS_cerebellar",16,3,.093,.761),
    ("EDSS_brainstem",24,3,1.510,.219),("EDSS_sensory",39,8,2.388,.122),
    ("EDSS_bowel_bladder",15,4,0,1),("EDSS_visual",13,3,0,1),
    ("EDSS_ambulation",11,6,2.642,.104),("EDSS_cerebral",17,4,0,1)]
ND = NormalDist()
Z95 = ND.inv_cdf(.975)
SQRT2 = sqrt(2)


def show(x, digits=11):
    return float(f"{float(x):.{digits}g}")


def pct(k,n):
    return 100*F(k,n)


def near(x, value, places=3):
    return abs(float(x)-float(value)) < .5*10**(-places)


def betacf(a,b,x):
    # Continued fraction for the incomplete beta function.
    eps=3e-15
    tiny=1e-300
    c=1.
    d=1.-(a+b)*x/(a+1.)
    d=1./(d if abs(d)>tiny else tiny)
    out=d
    for m in range(1,5000):
        mm=2*m
        f=m*(b-m)*x/((a+mm-1)*(a+mm))
        d=1.+f*d; d=1./(d if abs(d)>tiny else tiny)
        c=1.+f/c; c=c if abs(c)>tiny else tiny
        out*=d*c
        f=-(a+m)*(a+b+m)*x/((a+mm)*(a+mm+1))
        d=1.+f*d; d=1./(d if abs(d)>tiny else tiny)
        c=1.+f/c; c=c if abs(c)>tiny else tiny
        update=d*c
        out*=update
        if abs(update-1.)<eps:
            return out
    raise ArithmeticError("incomplete beta failed to converge")


def ibeta(a,b,x):
    if x==0.: return 0.
    if x==1.: return 1.
    scale=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return scale*betacf(a,b,x)/a
    return 1-scale*betacf(b,a,1-x)/b


def pt2(t,df):
    return ibeta(df/2,.5,df/(df+t*t))


def normal2(z):
    return erfc(abs(z)/SQRT2)


def twosample(a,s,b,d,n=68,m=18):
    vp=((n-1)*s*s+(m-1)*d*d)/(n+m-2)
    t=(a-b)/sqrt(vp*(1/n+1/m))
    x=s*s/n; y=d*d/m
    w=(a-b)/sqrt(x+y)
    df=(x+y)**2/(x*x/(n-1)+y*y/(m-1))
    return {"equal_var":[show(t),n+m-2,show(pt2(t,n+m-2))],
            "Welch":[show(w),show(df),show(pt2(w,df))]}


def counts(x,y,n=68,m=18):
    N=n+m
    s=x+y
    t=N-s
    det=abs(x*m-y*n)
    pstat=F(N*det*det,n*m*s*t)
    h=max(F(0),F(det)-F(N,2))
    ystat=N*h*h/(n*m*s*t)
    start=max(0,s-m)
    end=min(n,s)
    observed=comb(n,x)*comb(m,s-x)
    fw=sum(comb(n,k)*comb(m,s-k) for k in range(start,end+1)
           if comb(n,k)*comb(m,s-k)<=observed)
    return pstat,normal2(sqrt(pstat)),ystat,normal2(sqrt(ystat)),F(fw,comb(N,s))


def qi():
    out={}
    failed=[]
    for name,x,y,stat,p in ROWS:
        X,P,Y,Q,Fi=counts(x,y)
        methods=[method for method,S,T in
            (("Pearson",X,P),("Yates",Y,Q)) if near(S,stat) and near(T,p)]
        if not methods: failed.append(name)
        out[name]={"n68_count_n18_count":[x,y],"printed_chi2_P":[stat,p],
                  "Pearson":[show(X),show(P)],"Yates":[show(Y),show(Q)],
                  "Fisher_exact_two_sided":show(Fi),"printed_both_match":methods}
    return {"age_summary_n68_vs_n18":[[30.88,7.45],[51.44,5.52]],
            "age_printed_t_P":[-10.922,.079],
            "age_t_reconstruction":twosample(30.88,7.45,51.44,5.52),
            "rank_permutation_twice_tail_if_age_defines_same_groups":show(F(2,comb(86,18))),
            "ADL_t_reconstruction":twosample(20.87,5.61,24.50,6.94),
            "ADL_printed_abs_t_P":[2.323,.023],
            "classification_rows_matching_Pearson_or_Yates":len(ROWS)-len(failed),
            "classification_rows_lacking_either":failed,
            "categorical":out,
            "ADL_univariate":{
                "RRMS_reference_is_SPMS":
                    {"published_coefficient_SE_stat_CI_P":[-3.635,1.642,-2.213,[-6.900,-.371],.059],
                     "two_sided_normal_P":show(normal2(2.213)),
                     "two_sided_t_at_df87_P":show(pt2(2.213,87)),
                     "Wald_CI_critical_value_max_with_rounding":show(3.265/1.6415)},
                "interval_covariate":{
                    "published_coefficient_SE_stat_CI_P":[.022,.018,1.253,[-.012,.057],"<.001"],
                    "two_sided_normal_P":show(normal2(1.253)),
                    "two_sided_t_at_df87_P":show(pt2(1.253,87)),
                    "best_case_two_sided_normal_P_under_stat_rounding":show(normal2(1.2535))}
                 }}


def qu():
    hr_lo,hr_hi=.745,.755
    Lmin,Umax=.555,1.005
    pmax=.0445
    zlo=ND.inv_cdf(1-pmax/2)
    upper_wald=hr_hi**(1-Z95/zlo)
    min_p_for_printed_u=normal2(Z95/(1-log(.995)/log(hr_hi)))
    se_max_from_ci=log(Umax/Lmin)/(2*Z95)
    d=130
    half_l=log(hr_hi/Lmin)
    half_r=log(Umax/hr_lo)
    peak_lr=d*log(hr_lo)**2/4
    h=1.518
    w=Z95*log(h)/ND.inv_cdf(1-.052/2)
    return {
        "printed_MS_and_NMOSD_n":[130,318],
        "printed_NMOSD_female_n_table1":252,
        "printed_NMOSD_female_percent_abstract":79.6,
        "recomputed_NMOSD_female_percent_from_table1":show(pct(252,318)),
        "candidate_female_n_for_79_6_if_N318":[j for j in range(319) if near(pct(j,318),79.6,1)],
        "MS_passive_adjusted_section3_2_HR_versus_table2_and_abstract":[.075,.75],
        "MS_passive_printed_95CI_and_P":[.56,1.,.044],
        "MS_passive_same_two_sided_log_Wald_upper_CI_max":show(upper_wald),
        "min_same_Wald_P_compatible_with_U_rounding_1_00":show(min_p_for_printed_u),
        "MS_active_same_log_Wald_positive_control":{"underlying_HR":h,"P":.052,
            "CI":[show(h*exp(-w)),show(h*exp(w))]},
        "if_at_most_one_failure_per_person_and_ordinary_Cox":{
            "log_Wald_95_halfwidth_min_if_130_failures":show(2*Z95/sqrt(d)),
            "log_Wald_CI_SE_lower_if_130_failures":show(2/sqrt(d)),
            "largest_log_Wald_SE_from_independent_printed_CI_endpoints":show(se_max_from_ci),
            "minimum_failure_contributions_for_reported_Wald_CI_width":ceil(4/se_max_from_ci**2),
            "outward_log_radius_sides_upper":[show(half_l),show(half_r)],
            "minimum_failure_contributions_for_reported_right_profile_LR_radius":ceil(4*Z95**2/half_r**2),
            "profile_LR_statistic_upper_at_null":show(peak_lr),
            "profile_LR_standard_chi_square_P_lower":show(normal2(sqrt(peak_lr)))},
        "annualized_endpoint_constant_no_change_illustration":{
            "baseline":[2,2],"followup":[2,2],"duration_years":[2,4],
            "followup_only_div_per_year":[1,.5],"actual_difference_div_per_year":[0,0]},
    }


def main():
    p=ArgumentParser()
    p.add_argument("--check",action="store_true")
    opt=p.parse_args()
    out={"CMA_Qi":qi(),"JUSTC_Qu":qu()}
    if opt.check:
        saved=json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf8"))
        assert json.loads(json.dumps(out))==saved
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
