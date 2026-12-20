"""Recompute aggregate cross-tab checks. Python 3 standard library only."""
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

D = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))


def rnd(x):
    return round(float(x), 12)


def stats(c):
    tp, fp, fn, tn = c
    return {
        "tp_fp_fn_tn": list(c),
        "se_sp_ppv_npv_accuracy": [rnd(x) for x in (
            Fraction(tp, tp + fn), Fraction(tn, fp + tn), Fraction(tp, tp + fp),
            Fraction(tn, fn + tn), Fraction(tp + tn, sum(c)))],
    }


def pairing(n, a, b, u):
    return (a+b-u, u-b, u-a, n-u)


def feasible_union(n, a, b):
    return list(range(max(a, b), min(n, a+b)+1))


def chisq_yates(a, b, n):
    x, y, z, w = a, n-a, b, n-b
    delta = max(0, abs(x*w-y*z)-n)
    q = 2*n*delta**2/(n*n*(a+b)*(2*n-a-b))
    return q, math.erfc(math.sqrt(q/2))


def mcnemar(a, b):
    m = a+b
    return min(1, Fraction(2*sum(math.comb(m, i) for i in range(min(a, b)+1)), 2**m))


def chisq_independent(rows):
    col = [sum(c) for c in zip(*rows)]
    n = sum(col)
    result = Fraction()
    for row in rows:
        for obs, ct in zip(row, col):
            exp = Fraction(sum(row)*ct, n)
            result += (obs-exp)**2/exp
    return result


def exact_independent_3x2(positives, n_each):
    k = sum(positives)
    w0 = math.prod(math.comb(n_each, x) for x in positives)
    w = 0
    for a,b in itertools.product(range(k+1), repeat=2):
        counts = a,b,k-a-b
        if all(0 <= x <= n_each for x in counts):
            wc = math.prod(math.comb(n_each,x) for x in counts)
            if wc <= w0:
                w += wc
    return Fraction(w,math.comb(3*n_each,k))


def half_up_percent(numer, denom):
    return int(Fraction(100*numer,denom)+Fraction(1,2))


def liang(x):
    n,m = x["paired_reference_malignant_benign"]
    a,b,u = x["paired_tp_brush_biopsy_union"]
    tn_a,tn_b,tn_u = x["paired_tn_brush_biopsy_union"]
    f_a,f_b,f_u = m-tn_a,m-tn_b,m-tn_u
    allowed_fp = feasible_union(m,f_a,f_b)
    both,a_only,b_only,neither = pairing(n,a,b,u)
    assert min(both,a_only,b_only,neither) >= 0
    pairs = (
        ("brush_vs_biopsy",a,b,a_only,b_only),
        ("brush_vs_union",a,u,0,b_only),
        ("biopsy_vs_union",b,u,0,a_only),
    )
    ps = {}
    for index,(name,p1,p2,d1,d2) in enumerate(pairs):
        y,p = chisq_yates(p1,p2,n)
        pair = mcnemar(d1,d2)
        assert round(y,2) == x["printed_pairwise_chi_square"][index]
        ps[name] = {
            "first_only_second_only": [d1,d2], "independent_yates_chi_square": rnd(y),
            "independent_yates_p": rnd(p), "exact_paired_two_sided_p": rnd(pair),
            "exact_paired_bonferroni_three_p": rnd(min(1,3*pair))
        }
    all_tp,all_fp,all_fn,all_tn = x["all_first_brush_tp_fp_fn_tn"]
    all_pos = x["text_first_brush_explicit_malignant_among_final_malignancies"]
    assert all_pos == all_tp+all_fp
    assert [all_tp+all_fn,all_fp+all_tn] == x["counts_total_final_malignant_benign"]
    assert all_fp == f_a
    q0 = chisq_independent([(z,n-z) for z in (a,b,u)])
    assert round(float(q0),2) == x["printed_omnibus_malignant_chi_square"]
    q = Fraction(2*(3*(a*a+b*b+u*u)-(a+b+u)**2),3*(a+b+u)-(9*both+4*(a_only+b_only)))
    f0 = exact_independent_3x2((f_a,f_b,f_u),m)
    rn = x["repeat_selected_malignant_benign"][0]
    stages = x["repeat_positive_stages"]
    assert x["repeat_eventual_false_positives"] == 0
    sub = x["malignancy_site_cells"]
    return {
        "final_benign_brush_biopsy_union_printed_fp": [f_a,f_b,f_u],
        "final_benign_or_feasible_fp": allowed_fp,
        "published_combined_diagnostics":stats((u,f_u,n-u,tn_u)),
        "or_feasible_combined_diagnostics":[stats((u,k,n-u,m-k)) for k in allowed_fp],
        "final_malignant_pair_both_brush_only_biopsy_only_neither": [both,a_only,b_only,neither],
        "pairwise_sensitivity_tests": ps,
        "omnibus_malignant_independent_pearson_chi_square":rnd(q0),
        "omnibus_malignant_paired_cochran_q":rnd(q),
        "omnibus_malignant_paired_cochran_asymptotic_p":rnd(math.exp(-float(q)/2)),
        "published_benign_margins_independent_exact_p":rnd(f0),
        "first_brush_table_all":stats(x["all_first_brush_tp_fp_fn_tn"]),
        "first_brush_alternate_text_sensitivity":rnd(Fraction(all_pos,all_tp+all_fn)),
        "site_published_and_recomputed_percents":{k:[r,rnd(Fraction(100*j,n0))] for k,(j,n0,r) in sub.items()},
        "site_sum_tp_and_n":[sum(z[0] for z in sub.values()),sum(z[1] for z in sub.values())],
        "repeat_first_and_ever_positive_in_malignant_fraction":[rnd(Fraction(stages[0],rn)),rnd(Fraction(sum(stages),rn))]
    }


def bang(x):
    nm,nb = x["malignant_benign"]
    (pm,tm,negm),(pb,tb,negb) = x["t6_poly_tri_tetra_negative_by_reference"]
    assert [pm+tm+negm,pb+tb+negb] == [nm,nb]
    nc,dc = x["t8_cca_total_dominant"]
    f,d = x["t8_no_cca_actively_followed_total_dominant"]
    assert nc == pm and d == 0
    unknown_benign = pb-f
    (da,na),(db,nb0)=x["printed_dominant_comparison_cca_and_total"]
    assert na+nb0==pm+pb and da==dc and da+db>pm
    return {
        "t6_polysomy_only":stats((pm,pb,nm-pm,nb-pb)),
        "t6_trisomy_or_tetrasomy_only":stats((tm,tb,nm-tm,nb-tb)),
        "t6_polysomy_or_trisomy_or_tetrasomy":stats((pm+tm,pb+tb,negm,negb)),
        "t7_integer_numerators_rounding_to_72_pct_at_n56":[
            x for x in range(nm+1) if half_up_percent(x,nm)==72],
        "printed_dominant_subgroups_sum_cca_n":[da+db,na+nb0],
        "t6_polysomy_cca_n":[pm,pm+pb],
        "t8_dominant_given_cca_and_polysomy":rnd(Fraction(dc,nc)),
        "joint_specificity_range_under_common_179_benign_comparator":[
            rnd(Fraction(nb-unknown_benign,nb)),1.0],
        "joint_malignancy_fraction_range_if_common_definition":[
            rnd(Fraction(dc,dc+unknown_benign)),1.0],
        "unknown_dominant_status_among_non_cca_polysomy":unknown_benign,
    }


def pu(x):
    rows = x["labeled_cytology_malignant_fishplus_malignant_fishminus_benign_fishplus_benign_fishminus"]
    m,n = x["true_malignant_benign"]
    ma,ms,at,ng = [rows[k] for k in ("malignant","suspicious","atypical","negative")]
    fish = [sum(c) for c in zip(*rows.values())]
    assert [sum(fish[:2]),sum(fish[2:])] == [m,n]
    assert [sum(c) for c in zip(*x["histology_followup_reference_sources"].values())]==[m,n]
    fv,fb = fish[0],fish[2]
    cv,cb = sum(ma[:2]),sum(ma[2:])
    uv,ub = fv+ma[1],fb+ma[3]
    summary = {}
    four = [x["mr_imaging_tp_fp_fn_tn"],(cv,cb,m-cv,n-cb),
            (fv,fb,m-fv,n-fb),(uv,ub,m-uv,n-ub)]
    for key, (tp,fp,fn,tn), val in zip(("imaging","cytology","fish","union"),four,x["printed_mr_cytology_fish_or_auc"]):
        balanced = (Fraction(tp,tp+fn)+Fraction(tn,tn+fp))/2
        assert abs(float(balanced)-val)<.0005
        summary[key] = {**stats((tp,fp,fn,tn)),"one_binary_point_trapezoid_auc":rnd(balanced)}
    ff=x["t6_ffpe_rows_brush_cols"]
    fill=[sum(rr) for rr in ff]
    cc=[sum(c) for c in zip(*ff)]
    cols=[cc[0]+cc[2],cc[1]+cc[3]]
    assert cols==x["t6_printed_ffpe_positive_negative_row_heads"]
    assert [x[1] for x in x["t5_ffpe_ppv_npv_fractions"]]==fill
    return {
        "t6_ffpe_actual_row_margins":fill,
        "t6_brush_column_margins_reproduce_printed_row_heads":cols,
        "t5_ffpe_ppv_npv_reproduced": [rnd(Fraction(a,b)) for a,b in x["t5_ffpe_ppv_npv_fractions"]],
        "t1_t2_four_aligned_results":summary,
        "if_suspicious_cytology_is_also_positive":{
            "cytology_sensitivity":rnd(Fraction(cv+sum(ms[:2]),m)),
            "joint_sensitivity":rnd(Fraction(uv+ms[1],m))
        },
        "fish_vs_union_malignant_exact_p":[rnd(mcnemar(0,ma[1])),[0,ma[1]]],
    }


out = {
    "liang2024":liang(D["liang2024"]),
    "bangarulingam2010":bang(D["bangarulingam2010"]),
    "pu2020":pu(D["pu2020"]),
    "bowlus2023_citation_bookkeeping":D["bowlus2023"],
    "barr_fritcher2015_evaluation_domains":D["barr_fritcher2015"],
    "navaneethan2014_classification_control":D["navaneethan2014"],
}
print(json.dumps(out,indent=2,sort_keys=True))
