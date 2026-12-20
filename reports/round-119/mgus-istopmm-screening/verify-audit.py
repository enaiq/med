#!/usr/bin/env python3
"""Recompute the audit offline from the published aggregate inputs alongside this file."""
from fractions import Fraction
from math import exp, lgamma, log, log1p, sqrt
from pathlib import Path
import json

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))

def pct(a, b):
    return 100 * a / b

def compatible(a, b, reported, precision):
    target = Fraction(str(reported))
    return abs(Fraction(100 * a, b) - target) <= Fraction(1, 2 * 10**precision)

def cdf(k, n, p):
    if k < 0:
        return 0.
    if p == 0.:
        return 1.
    if p == 1.:
        return float(k >= n)
    q = 1-p
    t = exp(lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)+k*log(p)+(n-k)*log1p(-p))
    out = t
    for j in range(k, 0, -1):
        t *= j*q/((n-j+1)*p)
        out += t
    return out

def solve_cdf(k, n, target):
    lo, hi = 0., 1.
    for _ in range(54):
        mid = (lo+hi) / 2
        if cdf(k, n, mid) > target:
            lo = mid
        else:
            hi = mid
    return (lo+hi) / 2

def binomial_summary(x, n):
    lo = 100*solve_cdf(x-1, n, .975)
    hi = 100*solve_cdf(x, n, .025)
    return [pct(x,n),lo,hi]

def beijing():
    a = D["beijing"]
    n = a["n"]
    cands = [j for j in range(790, 863) if compatible(j,n,a["main_prevalence_pct"],2)]
    exact_round = [x for x in cands if [round(e,2) for e in binomial_summary(x,n)[1:]] == a["main_exact_ci_pct"]]
    m = [p[0] for p in a["prose_m_protein"]]
    m_r = [p[1] for p in a["prose_m_protein"]]
    # The stated values have two decimal places; search a conservative full interval.
    dens = [[k for k in range(num,n+1) if compatible(num,k,p,2)] for num,p in zip(m,m_r)]
    strat = [{"age":age,"n":den,"x":num,"calc_pct":pct(num,den),"supplement_pct":tab,
              "body_pct":body,"body_exact_round_compatible":compatible(num,den,body,k),
              "printed_minus_male_female_subtotals_n":den-(m_n+f_n)}
             for (age,num,den,tab,body,k,_m,m_n,_f,f_n) in a["strata"]]
    return {
        "body_count_with_exact_p_and_CI_pct": binomial_summary(a["main_cases"],n),
        "supplement_count_with_exact_p_and_CI_pct": binomial_summary(a["supp_total"][0],n),
        "overall_case_counts_reachable_by_printed_p_alone": cands,
        "overall_case_counts_reachable_by_printed_p_and_usual_exact_CI_rounding": exact_round,
        "percent_examples_recover_denominators":dens,
        "percent_examples_common_denominator":sorted(set(dens[0]) & set(dens[1])),
        "sum_age_strata":{"n":sum(z["n"] for z in strat),"x":sum(z["x"] for z in strat)},
        "sum_sex_case_counts":a["supp_male"][0]+a["supp_female"][0],
        "strata":strat,
        "rollups_pct_ci":{k:binomial_summary(*v[:2]) for k,v in a["rollups"].items()},
        "under50_sum_strata_n":sum(z["n"] for z in strat[:2]),
        "ma_overall_pct":pct(*a["ma_total"]),
        "ma_51_60_calculated_pct":pct(*a["ma_51_to_60"][:2])
    }

def inv2(a,b,c):
    d=a*c-b*b
    return c/d,-b/d,a/d

def fit_sex(rows):
    beta0,beta1=-6.,.05  # centered at 65 years
    obs=[(row[9]-65,row[4],round(Fraction(row[5]*row[8],row[7])),row[2]) for row in rows]
    for _ in range(30):
        a=b=c=u=v=0.
        for x,n,k,_ in obs:
            p=1/(1+exp(-beta0-beta1*x))
            w=n*p*(1-p)
            e=k-n*p
            a+=w
            b+=w*x
            c+=w*x*x
            u+=e
            v+=e*x
        i,j,l=inv2(a,b,c)
        d0,d1=i*u+j*v,j*u+l*v
        beta0+=d0
        beta1+=d1
        if max(abs(d0),abs(d1))<1e-13:
            break
    else:
        raise ArithmeticError("IRLS failed to converge")
    info=[0.,0.,0.]
    p_pred=[]
    for x,n,k,pop in obs:
        p=1/(1+exp(-beta0-beta1*x))
        grad=p*(1-p)
        for h in range(3):
            info[h]+=n*grad*x**h
        p_pred.append((p,pop,grad,x))
    return p_pred,inv2(*info),sum(z[2] for z in obs)

def aggregate_fit(fitted, start=0):
    n=wt=v_diag=v_cov=0.
    for pred,(a,b,c),_ in fitted:
        sx=sy=0.
        for p,ni,g,x in pred[start:]:
            n+=ni
            wt+=ni*p
            wi=ni*g
            sx+=wi
            sy+=wi*x
            v_diag+=wi**2*(a+2*b*x+c*x*x)
        v_cov+=a*sx*sx+2*b*sx*sy+c*sy*sy
    p=100*wt/n
    se0,se1=100*sqrt(v_diag)/n,100*sqrt(v_cov)/n
    return {"n":int(n),"expected_cases":wt,"point_pct":p,
            "se_assuming_independent_predictions_pp":se0,"se_with_fitted_covariance_pp":se1,
            "conditional_interval_author_algorithm_pct":[p-1.96*se0,p+1.96*se0],
            "conditional_interval_with_fitted_covariance_pct":[p-1.96*se1,p+1.96*se1]}

def iceland():
    a = D["iceland"]
    ix = [a["rows"][:5],a["rows"][5:]]
    assert {r[0] for r in ix[0]} == {"female"} and {r[0] for r in ix[1]} == {"male"}
    fitted = [fit_sex(xx) for xx in ix]
    s = [[sum(row[j] for row in xx) for j in range(2,9)] for xx in ix]
    fields=a["row_fields"][2:9]
    n_pop,c,n,r,arm,bm,k=(u+v for u,v in zip(*s))
    all_r=aggregate_fit(fitted)
    f_subfit,m_subfit=([round(100*pr[0],2) for pr in z[0]] for z in fitted)
    assert f_subfit+m_subfit==a["paper_table2_strata_fit_pct"]
    assert [round(z,2) for z in [all_r["point_pct"]]+all_r["conditional_interval_author_algorithm_pct"]]==a["reported_prevalence"]["all"]
    j=a["jco_2026"]
    nested=a["nested_model"]
    tp=nested["referred_smm"]+nested["referred_mm"]
    fn=nested["deferred_smm"]+nested["deferred_active_mm"]
    tn=nested["deferred_n"]-fn
    fp=nested["referred_n"]-tp
    assert tp+fn==nested["positive"] and tp+tn+fp+fn==nested["n"]
    return {
        "sex_table2":dict(zip(("female","male"),[dict(zip(fields,x)) for x in s])),
        "totals_released_author_aggregate_table":dict(zip(fields,(n_pop,c,n,r,arm,bm,k))),
        "text_vs_table_2_screened_difference_male_female":[a["paper_results_conducted"]["male"]-s[1][2],a["paper_results_conducted"]["female"]-s[0][2]],
        "population_coverage_methods_2023_pct":pct(n,n_pop),
        "consented_coverage_methods_2023_pct":pct(n,a["paper_results_conducted"]["consented"]),
        "smm_raw_fraction_all_observed_pct":pct(a["paper_results_conducted"]["smm_detected_all_arms_at_baseline"],n),
        "smm_arm3_biopsy_positive_pct":pct(k,bm),
        "smm_two_stage_unstratified_pct":100*(r/n)*(k/bm),
        "fitted_published_strata_pct":f_subfit+m_subfit,
        "fitted_totals":all_r,
        "fitted_sex_point_pct":{"female":aggregate_fit(fitted[:1])["point_pct"],"male":aggregate_fit(fitted[1:])["point_pct"]},
        "fitted_rounded_expectations_total":sum(z[2] for z in fitted),
        "interval_width_increase_pct":pct(all_r["se_with_fitted_covariance_pp"],all_r["se_assuming_independent_predictions_pp"])-100,
        "haematologica_spep_mgus_pct":pct(*a["haematologica_spep_mgus"]),
        "ash_2021_screened_mgus_pct":pct(*a["ash_2021_screened_mgus"]),
        "jco_2026_screened_over_invited_pct":pct(j["screened"],j["invited"]),
        "jco_2026_screened_over_consented_pct":pct(j["screened"],j["consented"]),
        "jco_2026_absolute_coverage_printed_minus_computed_pp":j["abstract_screened_pct_of_invited"]-pct(j["screened"],j["invited"]),
        "nested_bone_marrow_10pct":{
            "confusion_TP_FN_FP_TN":[tp,fn,fp,tn],
            "sensitivity_pct":pct(tp,tp+fn),"specificity_pct":pct(tn,tn+fp),
            "PPV_pct":pct(tp,tp+fp),"NPV_pct":pct(tn,tn+fn),
            "deferred_with_smm_over_deferred_pct":pct(fn,nested["deferred_n"]),
            "deferred_with_smm_over_all_pct":pct(fn,nested["n"]),
            "deferred_with_smm_over_true_positive_pct":pct(fn,nested["positive"])
        }
    }

def r132(x):
    if isinstance(x,float):
        return round(x,9)
    if isinstance(x,list):
        return [r132(v) for v in x]
    if isinstance(x,dict):
        return {k:r132(v) for k,v in x.items()}
    return x

p=D["promise"]
p_groups=p["ms_mgus_high_risk_groups"]
assert [sum(z[k] for z in p_groups) for k in range(2)] == p["ms_mgus"][:2]
f=D["fudan"]
output={"beijing":beijing(),
        "iceland":iceland(),
        "fudan_positive_count_over_spep_test_count_pct":pct(f["author_positives_labeled_patients"],f["n_spep_tests"]),
        "promise": {key:pct(*p[key][:2]) for key in ["ms_mgus","ms_all_clonal","spep_ifx","ms_mgus_age50_all_sides"]}}
print(json.dumps(r132(output),sort_keys=True,indent=2,ensure_ascii=False))
