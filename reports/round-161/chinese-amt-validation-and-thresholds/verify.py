#!/usr/bin/env python3
"""R161: recompute checks from public printed aggregates, without network."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb, erfc, exp, sqrt
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))


def rounded(x, digits=10):
    return round(float(x), digits)


def window(x):
    s = str(x)
    d = len(s.partition(".")[2])
    v, h = F(s), F(1, 2 * 10**d)
    return v - h, v + h


def compatible_integers(a, b):
    return list(range(-(-a.numerator // a.denominator), b.numerator // b.denominator + 1))


def includes(x, v):
    lo, hi = window(x)
    return float(lo) <= float(v) <= float(hi)


def candidates_pct(text, n):
    a, b = window(text)
    return [k for k in compatible_integers(a*n/100, b*n/100) if 0 <= k <= n]


def mean_lattice(mean, n, sessions):
    a, b = window(mean)
    m = n*sessions
    return a*m, b*m


def two_stage_rounding_pairs(mean, n):
    # Two session means rounded separately to 2 decimals and averaged, then
    # rounded again. Count unordered possibilities, without returning sums.
    def half_up(x):
        return (x+F(1,2)).numerator//(x+F(1,2)).denominator
    published_cents = F(mean)*100
    rounded_session_means = [half_up(F(100*s,n)) for s in range(10*n+1)]
    return sum(half_up(F(x+y,2)) == published_cents
               for i,x in enumerate(rounded_session_means)
               for y in rounded_session_means[i:])


def study_wu(d):
    out = {}
    for g in d["groups"]:
        n, mean = g["n"], g["mean"]
        out[g["role"]] = {"two_stage_half_up_rounding_pairs":two_stage_rounding_pairs(mean,n)}
        for sessions in (1, 2):
            a, b = mean_lattice(mean, n, sessions)
            max_m = max(m for m in range(1, n+1)
                        if compatible_integers(*mean_lattice(mean, m, sessions)))
            assert not compatible_integers(a, b)
            out[g["role"]][str(sessions)] = {
                "full_nominal_people": n, "equal_sessions_each": sessions,
                "score_sum_closed_interval": [rounded(a), rounded(b)],
                "eligible_full_integer_sums": [],
                "largest_compatible_effective_person_count_if_less_than_nominal": max_m,
            }
    return out


def mean_sd_t(m, n, a, b, sa, sb):
    delta = a-b
    N = m+n
    within_ss = (m-1)*sa*sa + (n-1)*sb*sb
    between_ss = F(m*n, N)*delta*delta
    return {
        "weighted_mean": (m*a+n*b)/N,
        "pooled_overall_sample_sd": sqrt((within_ss+between_ss)/(N-1)),
        "welch_t": float(delta) / sqrt(sa*sa/m + sb*sb/n),
        "pooled_variance_t": float(delta) / sqrt(within_ss/(N-2) * F(N,m*n)),
    }


def generalized_chi(t):
    row = [sum(x) for x in t]
    col = list(map(sum, zip(*t)))
    N = sum(row)
    terms = [(F(t[i][j]), F(row[i]*col[j],N))
             for i,j in product(range(len(row)),range(len(col)))]
    return sum((x-e)**2/e for x,e in terms), sum(max(F(0), abs(x-e)-F(1,2))**2/e for x,e in terms)


def fisher_two_sided_2x2(t):
    a, b = t[0]; c, d = t[1]
    m, n, p = a+b, c+d, a+c
    probs = {x:F(comb(p,x)*comb(m+n-p,m-x),comb(m+n,m))
             for x in range(max(0,m-(m+n-p)), min(p,m)+1)}
    return sum(v for v in probs.values() if v <= probs[a])


def feasible_aggregate_moments(mean, sd, n):
    a,b = window(mean)
    c,d = window(sd)
    for S in compatible_integers(n*a,n*b):
        # Integer scores imply square and score sums have the same parity.
        q0,q1 = (n-1)*c*c+F(S*S,n),(n-1)*d*d+F(S*S,n)
        for Q in compatible_integers(q0,q1):
            if (Q-S)%2 == 0:
                yield S,Q


def amt_moment_control(m,n,r):
    pm, ps, tw, tp = 0,0,0,0
    am,bm = r["group_means"]
    ad,bd = r["group_sample_sds"]
    for (a,A),(b,B) in product(feasible_aggregate_moments(am,ad,m),feasible_aggregate_moments(bm,bd,n)):
        N = m+n
        mean = F(a+b,N)
        if not includes(r["overall_mean"],mean):
            continue
        pm += 1
        overall_sd = sqrt((A+B-F((a+b)**2,N))/(N-1))
        if not includes(r["overall_sample_sd"],overall_sd):
            continue
        ps += 1
        an = F(A)-F(a*a,m)
        bn = F(B)-F(b*b,n)
        diff = F(a,m)-F(b,n)
        tw += includes(r["t"],float(diff)/sqrt(an/(m*(m-1))+bn/(n*(n-1))))
        tp += includes(r["t"],float(diff)/sqrt((an+bn)/(N-2)*(F(1,m)+F(1,n))))
    assert tp > 0 and tw == 0
    return {"candidate_pairs_also_overall_mean":pm, "also_overall_sample_sd":ps,
            "also_printed_pooled_t":tp,"also_printed_welch_t":tw}


def study_lam(d):
    m, n = d["n"]
    rows = {}
    for label, r in d["rows"].items():
        a, b = r["group_means"]
        sa, sb = r["group_sample_sds"]
        points = mean_sd_t(m,n,*map(F,[a,b,sa,sb]))
        # Here the subgroup mean intervals are strictly ordered, so the extreme
        # squared difference is at corners, as are all other moment extrema.
        assert window(a)[1] < window(b)[0] or window(b)[1] < window(a)[0]
        corners = [mean_sd_t(m,n,*v) for v in product(*map(window,[a,b,sa,sb]))]
        bounds = {k:[min(x[k] for x in corners),max(x[k] for x in corners)] for k in points}
        overlap = lambda k, p: max(float(bounds[k][0]),float(window(p)[0])) <= min(float(bounds[k][1]),float(window(p)[1]))
        rows[label] = {
            "point_calculations":{k:rounded(v) for k,v in points.items()},
            "near_rounding_ranges_closed":{k:list(map(rounded,v)) for k,v in bounds.items()},
            "printed_mean_overlaps":overlap("weighted_mean",r["overall_mean"]),
            "printed_sd_overlaps":overlap("pooled_overall_sample_sd",r["overall_sample_sd"]),
            "printed_t_overlaps_welch":overlap("welch_t",r["t"]),
            "printed_t_overlaps_pooled":overlap("pooled_variance_t",r["t"]),
        }
    age = d["rows"]["age"]
    am, bm = [window(x)[1] for x in age["group_means"]]
    ll = window(age["overall_mean"])[0]
    assert am < ll < bm
    # When only effective counts decrease, the upper weighted mean is attained
    # at the upper endpoints of the two group intervals.
    effective = [(u,v) for u,v in product(range(1,m+1),range(1,n+1))
                 if (u*am+v*bm)/(u+v) >= ll]
    max_total = max(u+v for u,v in effective)
    age_t_bound_delta = bm-window(age["group_means"][0])[0]
    age_t_bound_sd = min(window(x)[0] for x in age["group_sample_sds"])
    # Either ordinary test has variance per group at least sd_floor squared;
    # reducing the number of observations only increases the lower SE bound.
    age_t_bound = float(age_t_bound_delta)/(float(age_t_bound_sd)*sqrt(F(1,m)+F(1,n)))
    tr = d["published_results_threshold"]
    x, y = candidates_pct(tr["sensitivity_pct"],n), candidates_pct(tr["specificity_pct"],m)
    assert x == [36] and y == [27]
    px, yx = generalized_chi(d["sex_rows_by_group"])
    pe, _ = generalized_chi(d["education_rows_by_group"])
    sex = {
        "pearson_chi_square": rounded(px), "pearson_df1_p":rounded(erfc(sqrt(px/2))),
        "yates_chi_square": rounded(yx), "yates_df1_p":rounded(erfc(sqrt(yx/2))),
        "fisher_two_sided_p":rounded(fisher_two_sided_2x2(d["sex_rows_by_group"])),
        "printed_statistic_df1_p":rounded(erfc(sqrt(F(d["sex_chisquare"])/2))),
    }
    education = {"pearson_chi_square":rounded(pe),"pearson_df2_p":rounded(exp(-pe/2))}
    assert not any(rows["age"]["printed_"+a+"_overlaps"] for a in ["mean","sd"])
    assert age_t_bound < abs(float(window(age["t"])[1]))
    assert all(rows[k]["printed_mean_overlaps"] and rows[k]["printed_sd_overlaps"] for k in ["amt","cmmse","length_of_stay"])
    assert includes(d["education_chisquare"],pe) and includes(d["education_p"],education["pearson_df2_p"])
    return {
        "continuous_rows":rows,
        "amt_same_table_integer_moment_control":amt_moment_control(m,n,d["rows"]["amt"]),
        "age_only_reducing_group_denominators": {
            "minimum_required_impaired_fraction_for_overall_mean": rounded((ll-am)/(bm-am)),
            "maximum_total_if_group_means_and_overall_mean_all_match":max_total,
            "minimum_drop_from_printed_total":m+n-max_total,
            "common_abs_t_upper_bound_any_no_larger_counts": rounded(age_t_bound),
        },
        "cutoff_under_7_controls":{"sensitivity_numerator":x[0],"sensitivity_denominator":n,
                                   "specificity_numerator":y[0],"specificity_denominator":m},
        "sex_row_checks":sex,"education_row_controls":education,
    }


def rounds(d):
    p, q = d["n_positive"],d["n_negative"]
    cut = d["score_cut_points"]
    pp = [candidates_pct(r,p) for r in d["sensitivity_percent"]]
    nn = [candidates_pct(r,q) for r in d["specificity_percent"]]
    assert all(len(x)==1 for x in pp+nn)
    pp = [x[0] for x in pp]
    nn = [x[0] for x in nn]
    low_pos = [0]+pp+[p]; low_neg = [0]+[q-x for x in nn]+[q]
    def moments(cum, n):
        # Differencing a printed threshold staircase only to recover aggregate
        # first and second moments; no participant records are generated.
        S = sum(j*(y-x) for j,(x,y) in enumerate(zip(cum,cum[1:])))
        Q = sum(j*j*(y-x) for j,(x,y) in enumerate(zip(cum,cum[1:])))
        return F(S,n),sqrt((Q-F(S*S,n))/(n-1))
    ap, bp = moments(low_pos,p)
    an, bn = moments(low_neg,q)
    for role, (av,bv) in zip(("positive","negative"),[(ap,bp),(an,bn)]):
        t = d["table_1_"+role]
        assert includes(t["mean"],av) and includes(t["sample_sd"],bv)
    mark = {}
    for k in (6,7,8):
        j = cut.index(k)
        mark[str(k)] = {
            "rule":"score < "+str(k),"reference_positive_classified_positive":pp[j],
            "reference_negative_classified_negative":nn[j],"sensitivity":rounded(F(pp[j],p)),
            "specificity":rounded(F(nn[j],q)),
        }
    return {"cutoff_comparison_on_chu_only": mark,
            "within_chu_specificity_loss_percentage_points_6_to_7":rounded(F(100*(nn[5]-nn[6]),q)),
            "within_chu_specificity_loss_percentage_points_6_to_8":rounded(F(100*(nn[5]-nn[7]),q)),
            "published_cutoffs_with_unique_integer_rates":len(pp),
            "recovered_sample_aggregate":{
              "reference_positive_mean":rounded(ap), "reference_positive_sample_sd":rounded(bp),
              "reference_negative_mean":rounded(an), "reference_negative_sample_sd":rounded(bn)}
    }


def study_pan(d):
    rates = d["table1_correct_item_percents"]
    simplex = sum(F(r) for r in rates)/100
    a = sum(window(r)[0] for r in rates)/100
    b = sum(window(r)[1] for r in rates)/100
    p = d["n_table3_amtlowerthan8"]
    n = d["n_results"]
    q = d["n_table3_normal"]
    assert includes(d["amt_total_mean"],simplex)
    assert p == d["n_severe"] + d["n_moderate"]
    return {"table1_ten_item_sum_controls_total_mean":{"point":rounded(simplex),
               "near_rounding_range_closed":[rounded(a),rounded(b)]},
            "printed_results_minus_two_table3_groups":n-(p+q),
            "published_cognitive_dysfunction_share_pct_control":rounded(F(100*p,n)),
            "dysfunction_severity_subgroups_add_back_to":d["n_severe"]+d["n_moderate"]}


def main():
    out = {"round":DATA["round"],"wu_2003":study_wu(DATA["published_wu_abstract"]),
        "lam_2010":study_lam(DATA["published_lam_table_1"]),
        "chu_1995":rounds(DATA["published_chu_table_3"]),
        "pan_2015":study_pan(DATA["published_pan_aggregate"])}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
