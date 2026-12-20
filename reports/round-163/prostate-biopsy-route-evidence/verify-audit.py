#!/usr/bin/env python3
"""Audits printed group-level counts and explicitly conditional comparisons."""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from statistics import NormalDist
from math import comb, erfc, exp, log, sqrt
import json
import sys

Z975 = NormalDist().inv_cdf(0.975)


def v(x):
    return round(float(x), 12)


def pair(a, n, b, m):
    """Probability-ordered two-sided Fisher and uncorrected Pearson."""
    successes = a + b
    N = n + m
    def weight(i):
        return comb(n, i) * comb(m, successes - i)
    obs = weight(a)
    denom = comb(N, successes)
    f = F(sum(weight(i) for i in range(max(0, successes - m), min(n, successes) + 1)
              if weight(i) <= obs), denom)
    x2 = F(N * (a * m - b * n) ** 2, n * m * successes * (N - successes))
    return {"group_percent": [v(100 * F(a, n)), v(100 * F(b, m))],
            "difference_percentage_points": v(100 * (F(a, n) - F(b, m))),
            "fisher_two_sided": v(f), "pearson_chisq": v(x2),
            "pearson_p": v(erfc(sqrt(float(x2) / 2)))}


def compatible_count(n, displayed_pct):
    """Conventional nearest one decimal for numbers stated on a % scale."""
    midpoint = F(Decimal(displayed_pct))
    half = F(1, 20)
    return [i for i in range(n + 1) if midpoint - half <= 100 * F(i, n) < midpoint + half]


def chapter_cai(r, b, c):
    rows = r["rows"]
    before = [sum(z[i] for z in rows.values()) for i in range(2)]
    assert len(rows) == 13 and before == r["printed_groups"]
    assert rows["Hu 2024"] == b["analysis_count_by_tang_table1"]
    final_size = c["underwent_biopsy"]
    diff = [x - y for x, y in zip(final_size, rows["Hu 2024"])]
    conditional = [u + w for u, w in zip(before, diff)]
    conditional_nonindependent_min = max(0, sum(final_size) + sum(rows["Hu 2024"]) - c["randomized"])
    return {"table1_groups": before, "table1_total": sum(before),
            "hu_final_minus_interim_analysis": diff,
            "changing_hu_alone_in_table1_groups": conditional,
            "changing_hu_alone_in_table1_total": sum(conditional),
            "if_both_sets_in_final_randomized_frame_intersection_lower_bound": conditional_nonindependent_min}


def chapter_tang(r):
    reported = list(map(Decimal, r["perfect_tang_printed_detection_percent"]))
    actual = list(map(Decimal, r["perfect_source_targeted_gg2_plus_percent"]))
    assert reported == actual and r["perfect_tang_printed_detection_percent"][0] != r["perfect_tang_printed_detection_percent"][1]
    assert r["tang_column_order"] == r["perfect_source_order"][::-1]
    den = r["probe_already_disclosed_by_tang_footnote"]
    return {"perfect_literal_tp_minus_tr_pp": v(reported[1] - reported[0]),
            "perfect_source_tp_minus_tr_pp": v(actual[0] - actual[1]),
            "perfect_source_targeted_any_grade_tp_minus_tr_pp": v(
                Decimal(r["perfect_source_targeted_any_grade_percent"][0])
                - Decimal(r["perfect_source_targeted_any_grade_percent"][1])),
            "probe_already_disclosed_diagnostic_complications_analyzed_n": [
                sum(den["gg2_diagnostic_analyzed"]), sum(den["complications_analyzed"])]}


def wuk(mat, published_kappa):
    a, b, c, d = mat
    n = a + b + c + d
    po = F(a + d, n)
    pe = F((a + b)*(a + c) + (c + d)*(b + d), n*n)
    k = (po - pe)/(1-pe)
    pub = F(Decimal(published_kappa))
    assert 0 <= pe < 1 and k <= po < pub
    return {"po": v(po), "pe": v(pe), "cohen_kappa": v(k),
            "lower_bound_published_kappa_after_3_digit_rounding": v(pub - F(1, 2000)),
            "implied_pe_from_printed_point_with_unchanged_po": v((po-pub)/(1-pub)),
            "sensitivity_specificity_accuracy_pct": [v(100*F(a,a+c)),v(100*F(d,b+d)),v(100*po)]}


def chapter_wu(w):
    tr, tp = w["transrectal"], w["transperineal"]
    ar, nt = w["table5_cells_for_total_comparison_by_tp_then_tr"]
    ai, ni = w["table5_infection_by_tp_then_tr"]
    (m1,s1,n1),(m2,s2,n2)=w["table1_bmi_by_tp_then_tr"]
    def tvals(md, x, y):
        sp2 = ((n1-1)*x*x + (n2-1)*y*y)/(n1+n2-2)
        return [md/sqrt(x*x/n1+y*y/n2), md/sqrt(sp2*(1/n1+1/n2))]
    lower=tvals(abs(m1-m2)-.01,s1+.005,s2+.005)
    upper=tvals(abs(m1-m2)+.01,s1-.005,s2-.005)
    assert min(lower) > w["table1_bmi_t_printed"]
    return {"tr_kappa_table2": wuk(tr["cells_tp_fp_fn_tn"], tr["printed_kappa"]),
            "tp_kappa_table3": wuk(tp["cells_tp_fp_fn_tn"], tp["printed_kappa"]),
            "bmi_welch_pooled_abs_t": list(map(v,tvals(abs(m1-m2),s1,s2))),
            "bmi_abs_t_ranges_with_0_01_rounding_if_full_group_n": [list(map(v,z)) for z in zip(lower,upper)],
            "table5_total_if_counts_are_distinct_people": pair(*ar,*nt),
            "table5_only_infection_row": pair(*ai,*ni)}


def chapter_translate(b):
    a, z = b["diagnostic_mitt_gg2_plus"]
    n, m = b["diagnostic_mitt"]
    se = sqrt(1/a + 1/(n-a) + 1/z + 1/(m-z))
    beta = log(a*(m-z)/(z*(n-a)))
    wald = {"or":v(exp(beta)), "ci":[v(exp(beta-Z975*se)),v(exp(beta+Z975*se))],
            "wald_p":v(erfc(abs(beta)/se/sqrt(2)))}
    old = b["unadjusted_or_ci_p"]
    assert [round(wald["or"],2), *[round(y,2) for y in wald["ci"]], round(wald["wald_p"],3)] == old
    n2,m2 = b["randomized"]
    p,q = b["infection_hospitalization_through_day35"]
    x,y = b["infection_any_through_month4"]
    return {"raw_mitt_rates_and_tests":pair(a,n,z,m),"unadjusted_mitt_odds_wald":wald,
            "hospitalization_for_infection_by_35_days":pair(p,n2,q,m2),
            "any_infection_by_4_months":pair(x,n2,y,m2)}


def fixed_logrr(rows):
    logs=[]
    for a,n,b,m in rows:
        logs.append((log(a*m/(b*n)),1/(1/a-1/n+1/b-1/m)))
    weight = sum(w for _,w in logs)
    mu = sum(x*w for x,w in logs)/weight
    se = 1/sqrt(weight)
    return {"risk_ratio":v(exp(mu)), "wald_ci":[v(exp(mu-Z975*se)),v(exp(mu+Z975*se))],
            "two_sided_p":v(erfc(abs(mu)/se/sqrt(2)))}


def chapter_prevent(d, e, g, t):
    n,m=d["analysis_count_by_tang_table1"]
    gene = [compatible_count(n,x) for n,x in zip((n,m),d["gg2_plus_percent_in_tang_by_tp_then_tr"])]
    assert gene == [[151],[141]]
    assert [round(100*a[0]/n) for a,n in zip(gene,(n,m))] == d["gg2_plus_rounded_percent_in_trial_abstract"]
    q,r=d["infection_numerators_from_public_abstract"]
    a1,n1,b1,m1=gene[0][0],n,gene[1][0],m
    a2,b2=e["gg2_plus"]
    n2,m2=e["underwent_biopsy"]
    q2,r2=e["infection"]
    a3,b3=t["diagnostic_mitt_gg2_plus"]
    n3,m3=t["diagnostic_mitt"]
    g1,g2=g["qualifying_biopsy"]
    ga,gb=g["infection"]
    assert g1+g2+g["prevent_first_biopsy_contribution_n"]==g["pooled_n"]
    assert ga+gb+g["prevent_first_biopsy_contribution_events"]==g["pooled_infection_count"]
    out={"period_interim_infections":pair(q,n,r,m), "period_final_infections":pair(q2,n2,r2,m2),
         "repeat_standalone_infections":pair(ga,g1,gb,g2),
         "repeat_pooled_first_trial_arithmetic_deltas":{"participants":g["pooled_n"]-(g1+g2),
                                                        "events":g["pooled_infection_count"]-(ga+gb)},
         "interim_gg2_counts_uniquely_compatible_with_tang_rounded_percent":[a1,b1],
         "strictly_illustrative_first_biopsy_fixed_log_rr":{
             "using_interim_plus_translate":fixed_logrr([(a1,n1,b1,m1),(a3,n3,b3,m3)]),
             "using_final_plus_translate":fixed_logrr([(a2,n2,b2,m2),(a3,n3,b3,m3)]),
             "invalid_counterfactual_treating_interim_final_as_independent_includes_translate":
                 fixed_logrr([(a1,n1,b1,m1),(a2,n2,b2,m2),(a3,n3,b3,m3)])}}
    assert round(out["period_interim_infections"]["fisher_two_sided"],3)==d["p_infection"]
    assert round(out["period_final_infections"]["fisher_two_sided"],2)==e["p_infection"]
    assert round(out["repeat_standalone_infections"]["fisher_two_sided"],2)==g["published_p"]
    return out


def main():
    path = sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("aggregate-inputs.json")
    d = json.load(sys.stdin) if path=="-" else json.loads(Path(path).read_text(encoding="utf-8"))
    b,c,g,t=d["prevent_interim"],d["prevent_final"],d["prevent_2_public_abstract"],d["translate"]
    out = {"cai_table1":chapter_cai(d["cai_table1"],b,c), "tang_perfect":chapter_tang(d["tang_table1_and_perfect"]),
           "wu":chapter_wu(d["wu"]), "translate":chapter_translate(t), "prevent":chapter_prevent(b,c,g,t)}
    print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
