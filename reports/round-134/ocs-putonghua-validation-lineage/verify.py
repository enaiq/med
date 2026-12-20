#!/usr/bin/env python3
"""Recompute published aggregate tests, without network or participant records."""
import json
import math
from fractions import Fraction
from pathlib import Path

D = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
H = D["hong"]
L = D["lin"]


def between(v, center, tol):
    return abs(v - center) <= tol + 1e-12


def rounding(v, tol):
    return (v - tol, v + tol)


def weighted(x, n):
    return math.fsum(a * b for a, b in zip(x, n)) / sum(n)


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def integer_candidates(n, printed, width):
    return [i for i in range(n + 1) if between(i / n, printed, width)]


def fb_tail(f, d1=3, d2=96):
    # Simpson integration of I_x(d2/2,d1/2), with smooth integrand on [0,x].
    a, b = d2 / 2, d1 / 2
    x = d2 / (d2 + d1 * f)
    logbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    step = x / 8192
    def density(t):
        if t == 0:
            return 0.0
        return math.exp((a-1)*math.log(t)+(b-1)*math.log1p(-t)-logbeta)
    return (step / 3) * (density(x) + math.fsum(
        (4 if i % 2 else 2) * density(i * step) for i in range(1, 8192)))


def complete_subgroups():
    n = H["subgroup_n"]
    output = {}
    for label, means, sds, p, total_mean, total_sd, aucs, total_auc, auc_full in H["rows"]:
        m, a = weighted(means, n), weighted(aucs, n)
        d1, d2 = len(n)-1, sum(n)-len(n)
        major = math.fsum(k * (x-m)**2 for k, x in zip(n, means))
        minor = math.fsum((k-1) * sd**2 for k, sd in zip(n, sds))
        f = (major/d1)/(minor/d2)
        mean_ranges = [rounding(m, .005), rounding(total_mean, .05)]
        auc_ranges = [rounding(a, .0005), rounding(total_auc if auc_full is None else auc_full,
                                                     .005 if auc_full is None else .0005)]
        output[label] = {"weighted_mean":m, "mean_intervals":mean_ranges,
                         "mean_overlap":overlaps(*mean_ranges), "pooled_sd":math.sqrt((major+minor)/(sum(n)-1)),
                         "whole_sd_as_printed":total_sd, "ordinary_ANOVA_F":f,
                         "ordinary_ANOVA_point_p":fb_tail(f), "table7_p_as_printed":p,
                         "weighted_empirical_AUC":a, "AUC_intervals":auc_ranges,
                         "AUC_overlap":overlaps(*auc_ranges)}
    return output


def histograms(n, last=None):
    for c4 in range(n+1) if last is None else [last]:
        m = n-c4
        for c3 in range(m+1):
            for c2 in range(m-c3+1):
                for c1 in range(m-c3-c2+1):
                    yield [m-c3-c2-c1,c1,c2,c3,c4]


def moments(h):
    n = sum(h)
    s = sum(i*x for i,x in enumerate(h))
    q = sum(i*i*x for i,x in enumerate(h))
    return s/n, math.sqrt((q-s*s/n)/(n-1))


def auc(h, controls):
    n2 = sum(controls)
    denom = 2 * sum(h) * n2
    num = sum(h[i]*(2*sum(controls[i+1:])+controls[i]) for i in range(len(h)))
    return Fraction(num,denom)


def picture_naming():
    m = H["picture_naming"]
    cn = H["older_control_n"]
    tn = integer_candidates(cn, m["controls_specificity_percent"]/100, .0005)
    cs = [h for k in tn for h in histograms(cn,k) if all(between(v,x,.05) for v,x in zip(
        moments(h),(m["controls_mean"],m["controls_sd"])))]
    assert len(cs) == 1
    c = cs[0]
    _,means,sds,_,_,_,aucs,_,all_auc_as_printed = H["rows"][0]
    candidates = []
    for n, average, sd, a in zip(H["subgroup_n"], means, sds, aucs):
        group = []
        for h in histograms(n):
            am, sm = moments(h)
            if between(am,average,.005) and between(sm,sd,.005):
                ah=auc(h,c)
                if between(float(ah),a,.0005):
                    group.append((h,str(ah)))
        candidates.append(group)
    assert all(len(group)==1 for group in candidates)
    pool = [sum(group[0][0][i] for group in candidates) for i in range(5)]
    total=H["case_n"]
    whole_se = H["table6"][0][1]
    case_c4 = [total-tp for tp in integer_candidates(total,whole_se,.005)]
    possible_c3 = sorted({c3 for c4 in case_c4 for c3 in range(total-c4+1)
                    if between(float(auc([total-c4-c3,0,0,c3,c4],c)),all_auc_as_printed,.0005)})
    # With P75=2 and usual sample quantiles, at least 75 scores are at most 2.
    assert total == 100 and m["case_quartiles"][2] == 2
    q_ranges = [auc([total-c4-c3,0,0,c3,c4],c)
                for c4 in case_c4 for c3 in range(max(0,total-c4-75)+1) if total-c4>=75]
    return {"controls_unique_candidate_hist_0_to_4":c,"subgroup_candidate_counts":[len(x) for x in candidates],
            "subgroup_candidates":candidates,"pooled_hist_0_to_4":pool,
            "pooled_mean":moments(pool)[0],"pooled_sample_sd":moments(pool)[1],
            "pooled_AUC":float(auc(pool,c)),"pooled_sensitivity":1-pool[4]/sum(pool),
            "whole_cases_at_4_from_sensitivity":case_c4,"whole_cases_at_3_from_sensitivity_and_AUC":possible_c3,
            "whole_P75_and_sensitivity_AUC_range":[float(min(q_ranges)),float(max(q_ranges))]}


def crude_cutoff_ors():
    output = {}
    for label, se, sp, or_print, lower_print, upper_print in H["table6"]:
        tp, = integer_candidates(H["case_n"],se,.005)
        tn, = integer_candidates(H["older_control_n"],sp,.005)
        fn, fp = H["case_n"]-tp, H["older_control_n"]-tn
        or_math=(tp*tn)/(fn*fp)
        logs = math.sqrt(sum(1/k for k in (tp,tn,fn,fp)))
        output[label]={"OR_as_printed":or_print,"OR_recomputed":or_math,"OR_rounding_match":between(or_math,or_print,.005),
                       "CI_as_printed":[lower_print,upper_print],"ordinary_log_Wald_CI":[or_math*math.exp(k*1.96*logs) for k in (-1,1)]}
    return output


def sq_interval(lo,hi):
    return (0 if lo<=0<=hi else min(lo**2,hi**2), max(lo**2,hi**2))


def corrected_alpha(name, alpha, correlations, sds):
    k = len(correlations)
    alo, ahi = rounding(alpha, .005)
    v = [sq_interval(*rounding(s,.05)) for s in sds]
    vs=(sum(x[0] for x in v),sum(x[1] for x in v))
    mult = [(1-a*(k-1)/k)**-1 for a in (alo,ahi)]
    tv = (vs[0]*mult[0],vs[1]*mult[1])
    req = (vs[0]*(mult[0]-1),vs[1]*(mult[1]-1))
    bounds = []
    for r,s,x in zip(correlations,sds,v):
        rlo,rhi = rounding(r,.005)
        slo,shi = rounding(s,.05)
        r2 = sq_interval(rlo,rhi)
        k1 = math.sqrt(max(0.0,tv[0]-(1-r2[0])*x[1]))
        k2 = math.sqrt(max(0.0,tv[1]-(1-r2[1])*x[0]))
        prod = [a*b*c for a in (rlo,rhi) for b in (slo,shi) for c in (k1,k2)]
        bounds.append((min(prod)-r2[1]*x[1],max(prod)-r2[0]*x[0]))
    cs = [sum(x[i] for x in bounds) for i in (0,1)]
    return {"model":name,"summed_corrected_covariance_outer_range":cs,
            "alpha_implied_covariance_outer_range":req,
            "overlap":overlaps(cs,req)}


def reliability():
    out={}
    for label,a,r,sds,names in H["table3"]:
        k=len(r)
        norm2=sum(sq_interval(*rounding(x,.005))[1] for x in r)
        upper=k/(k-1)*(1-1/norm2)
        out[label]={"reported_alpha":a,"published_rounding_compatible_max_alpha_inclusive_sum":upper}
        if label=="attention":
            out[label]["under_corrected_item_total_primary"]=corrected_alpha("executive mixed",a,r,sds)
            out[label]["under_corrected_item_total_alternative"]=corrected_alpha("executive total",a,r,H["attention_alternative_sd"])
        if label=="memory":
            x,y=sds
            cov=r[0]*x*y
            out[label]["alpha_corrected_two_item_control"]=4*cov/(x*x+y*y+2*cov)
    a,b,c=H["executive_mixed_quartiles_as_labeled"]
    out["executive_mixed_sorted"]=(a<=b<=c)
    return out


def downstream():
    m=L["model5_exec"]
    b,s=m["beta"],m["se"]
    def signed_wald(z): return math.erfc(z/math.sqrt(2))
    odds = m["or"]
    return {"wald_p":signed_wald(b/s),
            "wald_p_range":[signed_wald((b+.0005)/(s-.0005)),signed_wald((b-.0005)/(s+.0005))],
            "table_4_and_figure1_p":m["table4_p"],"abstract_and_results_p_lt":m["abstract_and_section3_4_p_lt"],
            "beta_to_OR":math.exp(b),"wald_CI_at_print_centers":[math.exp(b+k*1.96*s) for k in (-1,1)],
            "opposite_referent_OR_at_print":1/odds,"code_maps_identical":L["adl_code_methods"]==L["adl_code_fig4"],
            "AUC_gap_if_same_evaluation":L["figure3_C_ROC"]-L["figure2_auc"],
            "Dxy_from_figure3_C_ROC":2*L["figure3_C_ROC"]-1}
    
p=D["propagation"]["official_translation_site"]
print(json.dumps({"complete_subgroups":complete_subgroups(),"picture_naming":picture_naming(),
                  "crude_cutoff_OR_positive_controls":crude_cutoff_ors(),"reliability":reliability(),
                  "downstream_lin2022":downstream(),
                  "official_website_controls":{"english":sum(p["english"][1:]),"chinese":sum(p["chinese"][1:]),
                  "published_article":H["younger_control_n"]+H["older_control_n"]}},
                 indent=2,sort_keys=True))
