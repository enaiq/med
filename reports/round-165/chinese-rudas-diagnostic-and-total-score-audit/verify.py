#!/usr/bin/env python3
"""Recompute public aggregate RUDAS table and binary metric relationships."""
from fractions import Fraction
from math import exp, lgamma, log, log1p, sqrt, ceil
from pathlib import Path
import json

I=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))


def odd(q):
    return q/(1-q)


def span2(q):
    return q-Fraction(5,1000),q+Fraction(5,1000)


def frac_prior(o):
    return o/(1+o)


def probs_from_pairs(se,sp,ppv,npv):
    return frac_prior(odd(ppv)*(1-sp)/se), frac_prior(sp*(1-npv)/((1-se)*npv))


def check_endpoint(row):
    se,sp,ppv,npv=map(Fraction,row["metrics"])
    old1=odd(se)*odd(sp)
    old2=odd(ppv)*odd(npv)
    a0,b0,p0,n0=[span2(q)[0] for q in (se,sp,ppv,npv)]
    a1,b1,p1,n1=[span2(q)[1] for q in (se,sp,ppv,npv)]
    bounds1=[odd(a0)*odd(b0),odd(a1)*odd(b1)]
    bounds2=[odd(p0)*odd(n0),odd(p1)*odd(n1)]
    pa,pb=probs_from_pairs(se,sp,ppv,npv)
    prevalence_from_ppv_range=[
        frac_prior(odd(p0)*(1-b1)/a1),frac_prior(odd(p1)*(1-b0)/a0)]
    prevalence_from_npv_range=[
        frac_prior(b0*(1-n1)/((1-a0)*n1)),frac_prior(b1*(1-n0)/((1-a1)*n0))]
    return {"threshold":row["threshold"],"auc":row["auc"],"printed_metrics":row["metrics"],
            "dor_from_sens_spec":float(old1),"dor_from_ppv_npv":float(old2),
            "dor_range_sens_spec":[float(x) for x in bounds1],
            "dor_range_ppv_npv":[float(x) for x in bounds2],
            "dor_ranges_overlap":max(bounds1[0],bounds2[0])<=min(bounds1[1],bounds2[1]),
            "implied_prevalence_from_ppv":float(pa),"implied_prevalence_from_npv":float(pb),
            "implied_prevalence_bands":[[float(x) for x in b] for b in
                  (prevalence_from_ppv_range,prevalence_from_npv_range)]}


def regularized_beta(x,a,b):
    if x<=0:return 0.0
    if x>=1:return 1.0
    if x>(a+1)/(a+b+2):
        return 1-regularized_beta(1-x,b,a)
    tiny=1e-290
    ap,am,ab=a+1,a-1,a+b
    c=1.0
    d=1-ab*x/ap
    d=1/(d if abs(d)>tiny else tiny)
    v=d
    for m in range(1,401):
        m2=2*m
        rr=m*(b-m)*x/((am+m2)*(a+m2))
        d=1+rr*d
        c=1+rr/c
        d=1/(d if abs(d)>tiny else tiny)
        c=c if abs(c)>tiny else tiny
        v*=d*c
        rr=-(a+m)*(ab+m)*x/((a+m2)*(ap+m2))
        d=1+rr*d
        c=1+rr/c
        d=1/(d if abs(d)>tiny else tiny)
        c=c if abs(c)>tiny else tiny
        f=d*c
        v*=f
        if abs(f-1)<2e-14:
            return exp(a*log(x)+b*log1p(-x)+lgamma(ab)-lgamma(a)-lgamma(b))*v/a
    raise ArithmeticError("incomplete beta did not converge")


def f_sf(value,df1,df2):
    value=float(value)
    return regularized_beta(df2/(df2+df1*value),df2/2,df1/2)


def pooled(rows):
    groups=[(x["n"],Fraction(x["mean"]),Fraction(x["sd"])) for x in rows["groups"]]
    n=sum(x[0] for x in groups)
    k=len(groups)
    mean=sum(ni*mi for ni,mi,_ in groups)/n
    mu_round=Fraction(1,20)  # published means/SDs: one decimal, inclusive endpoints
    within=[sum((n_i-1)*(s_i+w)**2 for n_i,_,s_i in groups) for w in (-mu_round,0,mu_round)]
    between=[Fraction(0)]*3
    for j,(n_i,m_i,_) in enumerate(groups):
        for n_z,m_z,_ in groups[:j]:
            diff=abs(m_i-m_z)
            for rr,dd in enumerate((max(0,diff-2*mu_round),diff,diff+2*mu_round)):
                between[rr]+=Fraction(n_i*n_z,n)*dd**2
    df1,df2=k-1,n-k
    F=between[1]*df2/(within[1]*df1)
    Fl=between[0]*df2/(within[2]*df1)
    Fu=between[2]*df2/(within[0]*df1)
    Fp=Fraction(rows["reported_f"])
    Fr=(Fp-Fraction(1,2000),Fp+Fraction(1,2000))
    Pp=Fraction(rows["reported_p"])
    Pr=(Pp-Fraction(1,2000),Pp+Fraction(1,2000))
    fp_tail_bounds=(f_sf(Fr[1],df1,df2),f_sf(Fr[0],df1,df2))
    return {
        "n":n,"weighted_grand_mean":float(mean),"grand_mean_rounding_bounds":[float(mean-mu_round),float(mean+mu_round)],
        "exact_mean_bounds_as_fractions":[str(mean-mu_round),str(mean+mu_round)],
        "F_degrees_of_freedom":[df1,df2],"ordinary_ANOVA_F":float(F),"ordinary_ANOVA_p":f_sf(F,df1,df2),
        "ANOVA_F_outer_bounds":[float(Fl),float(Fu)],
        "ANOVA_p_outer_bounds":[f_sf(Fu,df1,df2),f_sf(Fl,df1,df2)],
        "printed_F":rows["reported_f"],"printed_p":rows["reported_p"],
        "printed_F_can_match_group_moments_after_rounded_input":max(Fl,Fr[0])<=min(Fu,Fr[1]),
        "p_if_using_the_printed_F_and_df":f_sf(Fp,df1,df2),
        "p_bounds_if_using_printed_F_and_df":list(fp_tail_bounds),
        "printed_p_can_match_printed_F_and_df_after_rounding":
              max(fp_tail_bounds[0],float(Pr[0]))<=min(fp_tail_bounds[1],float(Pr[1]))
    }


J,T=I["chen_journal"],I["chen_thesis"]
same_target_columns={tag:[k for k in ("threshold","auc","metrics")
                 if J["thresholds"][tag][k]==T["thresholds"][tag][k]]
                 for tag in J["thresholds"]}
# Algebraic control, synthetic aggregate matrix (TP=72,FN=18,FP=12,TN=108).
control=[Fraction(72,90),Fraction(108,120),Fraction(72,84),Fraction(108,126)]
assert odd(control[0])*odd(control[1])==odd(control[2])*odd(control[3])==36

W=I["wang_stroke"]
w={k:pooled(part) for k,part in W["total_partitions"].items()}
assert all(v["n"]==W["analysed"] for v in w.values())
bound={k:tuple(map(Fraction,v["exact_mean_bounds_as_fractions"])) for k,v in w.items()}
age_edu=(max(bound["age"][0],bound["education"][0]),min(bound["age"][1],bound["education"][1]))
assert age_edu[0]<=age_edu[1]
gap=age_edu[0]-bound["sex"][1]
assert gap>0
hu=I["huzhou_validation"]
rf=Fraction(hu["reported_chi_square_over_df"])-1
rr=Fraction(hu["reported_rmsea"])
u=Fraction(1,2000)
model_n=[]
for n in range(2,hu["abstract_n"]+1):
    if max((rr-u)**2,(rf-u)/(n-1))<=min((rr+u)**2,(rf+u)/(n-1)):
        model_n.append(n)
R={
 "taipei":{
   "control_exact_DOR_synthetic":36,
   "journal_endpoints":{name:check_endpoint(row) for name,row in J["thresholds"].items()},
   "thesis_endpoints":{name:check_endpoint(row) for name,row in T["thresholds"].items()},
   "same_printed_columns_by_endpoint":same_target_columns,
   "same_dementia_threshold_auc_and_4_metrics":J["thresholds"]["dementia"]==T["thresholds"]["dementia"]
 },
 "changzhou":{
   "confirm_public_screened_and_complete":[W["screened"],W["analysed"]],
   "partitions":w,
   "age_and_education_grand_mean_common_band":[float(x) for x in age_edu],
   "sex_vs_age_education_grand_mean_minimum_gap":float(gap),
   "sex_vs_age_education_sum_units_minimum_gap":float(gap*W["analysed"]),
   "printed_adjusted_education_star_meets_printed_footnote":
       bool(W["adjusted_education_star"] and Fraction(W["adjusted_education_p"])<Fraction(W["star_footnote_cutoff"]))
 },
 "huzhou_only_conditional_cfa_denominator":{
   "complete_nominal_sample_standard_unscaled_RMSEA":sqrt(float(rf/(hu["abstract_n"]-1))),
   "CFA_sample_size_point_inversion":float(1+rf/(rr*rr)),
   "CFA_n_range_if_same_unscaled_model_N_minus_1_and_assuming_3dp_rounding":[min(model_n),max(model_n)]
 }
}
print(json.dumps(R,ensure_ascii=False,indent=2))
