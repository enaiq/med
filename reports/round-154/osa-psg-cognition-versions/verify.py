#!/usr/bin/env python3
"""Public aggregate replay. Rank vectors used below are synthetic controls only."""
from fractions import Fraction as F
from itertools import permutations, product
from math import erfc, exp, factorial, lgamma, log, log1p, prod, sqrt
import json


N1, N0 = 28, 86
N = N1 + N0
# Qin print pp. 1139–1140, tables 1–3.
printed = {
    "age": (60.57, 7.56, 54.46, 6.74, 5.058, "<.001"),
    "education": (8.17, 1.30, 9.69, 1.55, 4.671, "<.001"),
    "AHI": (32.81, 5.84, 24.04, 4.05, 8.866, "<.001"),
    "longest_apnea": (126.12, 10.55, 98.07, 9.21, 22.354, "<.001"),
    "hypopnea_index": (5.87, 1.06, 4.24, 0.85, 8.277, "<.001"),
    "ODI": (28.36, 5.82, 20.63, 4.88, 6.936, "<.001"),
    "N2_share": (34.29, 4.06, 27.20, 3.84, 8.368, "<.001"),
    "MSaO2": (91.02, 3.44, 95.92, 3.85, 6.009, "<.001"),
    "LSaO2": (74.17, 4.95, 85.20, 5.86, 8.966, "<.001"),
    "N3_share": (9.93, 2.93, 16.02, 3.20, 8.922, "<.001"),
    "N1_share": (46.92, 5.96, 48.03, 6.25, .826, ".410"),
    "REM_share": (8.86, 2.03, 8.75, 1.98, .254, ".881"),
}
cor = [
    ("AHI", -.265, "<.001"),
    ("longest_apnea", -.312, "<.001"),
    ("hypopnea_index", -.433, "<.001"),
    ("ODI", -.323, "<.001"),
    ("N2_share", -.134, ".025"),
    ("MSaO2", .494, "<.001"),
    ("LSaO2", .313, "<.001"),
    ("N3_share", -.142, ".121"),
    ("N1_share", .093, ".341"),
    ("REM_share", .038, ".790"),
]


def bounds(x, digits):
    p = F(str(x))
    h = F(1, 2*10**digits)
    return p-h, p+h


def pooled_replay(key, shown_mu, shown_sd):
    a,s,b,t = map(lambda z:F(str(z)),printed[key][:4])
    mu=(N1*a+N0*b)/N
    v=((N1-1)*s*s+(N0-1)*t*t+F(N1*N0,N)*(a-b)*(a-b))/(N-1)
    p_lo,p_hi=bounds(shown_mu,2)
    h=F(".005")
    maybe=[]
    for k in range(N+1):
        test=(k*a+(N-k)*b)/N
        if test+h>=p_lo and test-h<p_hi:
            maybe.append(k)
    return {"printed_overall_mean":shown_mu,"printed_overall_SD":shown_sd,
            "replayed_weighted_mean":float(mu),"replayed_pooled_sample_SD":sqrt(float(v)),
            "reported_group_count":N1,"compatible_first_group_counts_at_fixed_total":maybe,
            "compatible_at_28_86":mu+h>=p_lo and mu-h<p_hi}


def beta_cf(a,b,x):
    eps, tiny = 2e-14, 1e-300
    d=1-(a+b)*x/(a+1)
    if abs(d)<tiny:
        d=tiny
    d,c=1/d,1
    h=d
    for m in range(1,10001):
        j=2*m
        aa=m*(b-m)*x/((a-1+j)*(a+j))
        d=1+aa*d; c=1+aa/c
        if abs(d)<tiny: d=tiny
        if abs(c)<tiny: c=tiny
        d=1/d
        h*=d*c
        aa=-(a+m)*(a+b+m)*x/((a+j)*(a+1+j))
        d=1+aa*d; c=1+aa/c
        if abs(d)<tiny: d=tiny
        if abs(c)<tiny: c=tiny
        d=1/d
        delta=d*c
        h*=delta
        if abs(delta-1)<eps:
            return h
    raise ArithmeticError("beta continued fraction convergence")


def ibeta(a,b,x):
    if x<=0: return 0.
    if x>=1: return 1.
    k=exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*log(x)+b*log1p(-x))
    if x<(a+1)/(a+b+2):
        return k*beta_cf(a,b,x)/a
    return 1-k*beta_cf(b,a,1-x)/b


def t_p(t,df):
    return ibeta(df/2,.5,df/(df+t*t))


def t_stats(row):
    m,s,M,S,shown,p=row
    d=abs(m-M)
    def pooled(a,b):
        return sqrt(((N1-1)*a*a+(N0-1)*b*b)/(N-2)*(1/N1+1/N0))
    def welch(a,b):
        return sqrt(a*a/N1+b*b/N0)
    def check(se):
        lb,ub=(d-.01)/se(s+.005,S+.005),(d+.01)/se(s-.005,S-.005)
        return [lb,ub],lb<shown+.0005 and ub>=shown-.0005
    students,p_ok=check(pooled)
    welches,w_ok=check(welch)
    v0,v1=s*s/N1,S*S/N0
    vdf=(v0+v1)**2/(v0*v0/(N1-1)+v1*v1/(N0-1))
    return {"input":[m,s,M,S],"printed_t":shown,"printed_P":p,
            "pooled_t_at_printed_centers":d/pooled(s,S),"welch_t_at_printed_centers":d/welch(s,S),
            "pooled_t_rounding_range":students,"welch_t_rounding_range":welches,
            "pooled_t_compatible":p_ok,"welch_t_compatible":w_ok,
            "ordinary_two_sided_P_at_printed_t_df112":t_p(shown,N-2),
            "ordinary_two_sided_P_at_printed_t_df_welch_from_group_centers":t_p(shown,vdf)}


def corr_p(r,n):
    x=abs(r)
    return t_p(x*sqrt((n-2)/(1-x*x)),n-2)


def corr_row(x):
    key,r,p=x
    hi=abs(r)+.0005
    lo=abs(r)-.0005
    minimum=min(corr_p(hi,n) for n in range(3,N1+1))
    fits=[]
    for n in range(3,N1+1):
        pl,ph=corr_p(hi,n),corr_p(lo,n)
        if p.startswith("<"):
            if pl<float(p[1:]): fits.append(n)
        elif pl<float(p)+.0005 and ph>=float(p)-.0005:
            fits.append(n)
    return key, {"printed_r":r,"printed_P":p,"two_sided_t_approx_P_at_n28":corr_p(r,N1),
                 "smallest_two_sided_t_approx_P_for_n3_through_28_with_rounding":minimum,
                 "pair_n3_through_28_compatible_with_printed_r_and_P":fits}


def mom4(n,A,B):
    n2=n*(n-1);n3=n2*(n-2);n4=n3*(n-3)
    return (A*B/n+4*A*B/n2+3*(1-A)*(1-B)/n2+
            6*(2*A-1)*(2*B-1)/n3+(3-6*A)*(3-6*B)/n4)


def standardize(v):
    m=F(sum(v),len(v))
    x=[q-m for q in v]
    d=sum(q*q for q in x)
    return x,d


# Demonstrate the fourth-moment calculation independently by exact enumeration.
for aa,bb in [((1,2,3,4),(1,1,3,4)), ((1,1,2,4,5),(0,0,0,1,1))]:
    x,d=standardize(aa);y,e=standardize(bb);n=len(x)
    terms=[sum(a*b for a,b in zip(x,z)) for z in permutations(y)]
    assert sum(t*t for t in terms)/(d*e*factorial(n))==F(1,n-1)
    A=sum(t**4 for t in x)/d**2;B=sum(t**4 for t in y)/e**2
    assert sum(t**4 for t in terms)/(d*e)**2/factorial(n)==mom4(n,A,B)

# Complete CI sample, separately published 4 moderate and 24 mild.
# All low group ranks precede the high group ranks under the printed score definitions.
k=4
min_moca_rank_ss=F(N1*k*(N1-k),4)
max_rank_square=F((N1-1)**2,4)
max_A=max_rank_square/min_moca_rank_ss
max_fourth=max(mom4(N1,A,B)
               for A,B in product((F(1,N1),max_A),(F(1,N1),F(1))))
threshold=F(".1345")
min_perm=(F(1,N1-1)-threshold**2)**2 / max_fourth
assert min_perm>F(".0255")
# Additional diagnostic if PSG ranks are un-tied, without assuming MoCA tie pattern.
untied_psg=[]
for n in range(4,N1+1):
    values,d=standardize(tuple(range(1,n+1)))
    B=sum(t**4 for t in values)/d**2
    e=max(mom4(n,F(1,n),B),mom4(n,F(1),B))
    untied_psg.append(((F(1,n-1)-threshold**2)**2/e,n))
assert min(untied_psg)[1]==28

# Cohort duration range: both printed endpoints, the mean most favorable.
mean=F("5.805")
range_only_SS=(3-mean)**2+(10-mean)**2+(2*mean-13)**2/(N-2)
duration_min_sd=sqrt(float(range_only_SS/(N-1)))
assert duration_min_sd>.435
# Four stage shares close arithmetically, plus Pearson chi-square control.
compositional={str(i):sum(F(str(printed[k][i])) for k in ("N1_share","N2_share","N3_share","REM_share")) for i in (0,2)}
assert set(compositional.values())=={F(100)}
Pearson=F(N*(17*29-11*57)**2,(17+11)*(57+29)*(17+57)*(11+29))
# Public locked threshold table in Li et al., BMC Psychiatry 2026.
matrices={"training_OOF":[93,20,0,167],"internal_selection":[35,7,3,75],"Shenzhen_external":[56,9,1,126]}
reported={"training_OOF":(.929,1.,.893,.823,.903,.857),"internal_selection":(.917,.921,.915,.833,.875,.815),
          "Shenzhen_external":(.948,.982,.933,.862,.918,.884)}
def metrics(z):
    tp,fp,fn,tn=z;n=sum(z)
    return [(tp+tn)/n,tp/(tp+fn),tn/(tn+fp),tp/(tp+fp),
            2*tp/(2*tp+fp+fn),(tp*tn-fp*fn)/sqrt(prod([tp+fp,tp+fn,tn+fp,tn+fn]))]
for k,z in matrices.items():
    tp,fp,fn,tn=z
    possible = [c for c in product(range(tp+fn+1),range(tn+fp+1))
                if abs(c[0]/(tp+fn)-reported[k][1])<.0005
                and abs(c[1]/(tn+fp)-reported[k][2])<.0005]
    assert possible==[(tp,tn)]
    assert all(abs(u-v)<.0005 for u,v in zip(metrics(z),reported[k]))
beta0,beta1=-.616,.701
def inv_logit(z):return 1/(1+exp(-z))
cross=inv_logit(beta0/(1-beta1))
cal_at_30=inv_logit(beta0+beta1*log(.3/.7))
assert .228<cal_at_30<.231
overall={k:pooled_replay(k,*x) for k,x in {"age":(56.81,7.03),"education":(9.27,1.44)}.items()}
assert [o["compatible_first_group_counts_at_fixed_total"] for o in overall.values()]==[[44],[31,32]]
t_table={k:t_stats(v) for k,v in printed.items()}
assert [k for k,r in t_table.items() if not(r["pooled_t_compatible"] or r["welch_t_compatible"])]==["age","longest_apnea"]
corrs=dict(map(corr_row,cor))
assert all(not r["pair_n3_through_28_compatible_with_printed_r_and_P"] for r in corrs.values())
out={
    "Qin_table1_overall_mean_checks":overall,
    "Qin_table1_sex_positive_control":{"Pearson_X2":float(Pearson),"P":erfc(sqrt(float(Pearson)/2))},
    "Qin_observed_duration_endpoints_conditional_check":{
        "printed_range":[3,10],"printed_mean":5.80,"printed_SD":.43,
        "lowest_sample_SD_in_favorable_mean_rounding_envelope":duration_min_sd,
        "lowest_population_SD_in_favorable_mean_rounding_envelope":sqrt(float(range_only_SS/N))
    },
    "Qin_public_same_cohort_attribution":{"OSAHS":114,"CI":28,"reported_severity":[24,4],"CI_percentage":100*28/114},
    "Qin_population_sleep_stage_share_mean_sums":{"CI":float(compositional["0"]),"non_CI":float(compositional["2"])},
    "Qin_table1_and_2_t_rounding_replay":t_table,
    "Qin_table3_t_approximation":corrs,
    "Qin_N2_spearman_permutation_bound_given_complete_n28":{
        "n":28,"MoCA_separated_score_groups":[4,24],
        "rounding_upper_for_abs_r":float(threshold),
        "minimum_centered_rank_square_sum_for_MoCA":float(min_moca_rank_ss),
        "largest_centered_rank_square":float(max_rank_square),
        "upper_bound_MoCA_A4":float(max_A),"upper_bound_E_R4":float(max_fourth),
        "E_R2":1/27,"two_sided_P_lower_bound_any_ties":float(min_perm),
        "printed_P_upper_rounding_edge":.0255,
        "if_PSG_rank_untied_n4_through_28_lowest_P_lower_bound":float(min(untied_psg)[0]),
        "moment_formula_matches_small_exact_permutations":[4,5]
    },
    "Li_locked_RF_external_controls":{
        "matrix_order":["TP","FP","FN","TN"],"metric_order":["accuracy","sensitivity","specificity","precision","F1","MCC"],
        "three_reconstructed_compatible_matrices":matrices,
        "metrics_at_compatible_counts":{k:metrics(z) for k,z in matrices.items()},
        "published_calibration_mapping_raw_0_30":cal_at_30,
        "raw_fitted_probability_crossover":cross
    }
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
