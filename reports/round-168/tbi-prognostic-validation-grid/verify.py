#!/usr/bin/env python3
"""Offline checks of published TBI aggregate fields; Python standard library."""
import json
import math
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

# Liu Caixia 2024 (Zhengzhou), Tables 1–3 and bilingual abstract.
GOS_COUNTS = (81, 13, 31, 43, 42)
TOTAL = 210
DAY14_DEATHS = 57
# Model, endpoint, AUC, threshold, Youden, sensitivity, specificity, Brier.
# Numbers following endpoint are three-decimal display integers.
ZHENG = (
    ("IMPACT core", "gos_6m", 807, 712, 535, 878, 657, 179),
    ("IMPACT core", "death_6m", 868, 500, 599, 725, 874, 151),
    ("IMPACT CT", "gos_6m", 843, 745, 617, 927, 690, 164),
    ("IMPACT CT", "death_6m", 896, 585, 646, 761, 885, 144),
    ("IMPACT lab", "gos_6m", 845, 642, 505, 809, 696, 161),
    ("IMPACT lab", "death_6m", 892, 485, 580, 709, 871, 136),
    ("CRASH basic", "gos_6m", 747, 987, 509, 940, 569, 306),
    ("CRASH basic", "death_14d", 791, 851, 429, 547, 882, 348),
    ("CRASH CT", "gos_6m", 766, 982, 463, 851, 612, 308),
    ("CRASH CT", "death_14d", 797, 893, 420, 539, 881, 383),
)
# Liu Biao 2024 (Lingbi), Table 2: n, mean and SD of Rotterdam CT score.
LINGBI_SCORE = ((73, "3.05", "0.51"), (35, "4.03", "0.72"))
LINGBI_PT = (("12.71", "1.57"), ("13.45", "1.79"))
# Liu Biao 2024, Table 1: by outcome, yes then no.
HYPERTENSION = ((10, 25), (22, 41))
# Li 2020, Chinese Journal of Traumatology, Results: n, decimals as proportions.
XIJING_N, XIJING_OBS, XIJING_PRED = 578, F("0.239"), F("0.218")

def match(a, b, k, mode="nearest"):
    if mode == "nearest":
        return (2 * k - 1) * b <= 2000 * a < (2 * k + 1) * b
    if mode == "truncation":
        return k * b <= 1000 * a < (k + 1) * b
    raise ValueError(mode)

def options(k, top, mode):
    return [(a, b) for b in range(1, top + 1) for a in range(b + 1)
            if match(a, b, k, mode)]

def fixed(k, n, mode):
    return [a for a in range(n + 1) if match(a, n, k, mode)]

def render(fr):
    return {"exact": str(fr), "decimal": round(float(fr), 12)}

def ratio_window(fr, top):
    grid = {F(a, b) for b in range(1, top + 1) for a in range(b + 1)}
    return [render(max(x for x in grid if x < fr)), render(min(x for x in grid if x > fr))]

def zhengzhou():
    positive = dict(gos_6m=sum(GOS_COUNTS[:3]), death_6m=GOS_COUNTS[0],
                    death_14d=DAY14_DEATHS)
    modes = ("nearest", "truncation")
    common = {}
    rows = []
    for label, endpoint, auc, cutoff, youden, se, sp, bs in ZHENG:
        p = positive[endpoint]
        n = TOTAL - p
        row = {"model": label, "endpoint": endpoint, "positive": p, "negative": n,
               "auc": auc / 1000, "threshold": cutoff / 1000,
               "printed": dict(sensitivity=se/1000, specificity=sp/1000, youden=youden/1000),
               "printed_youden_equals_sum_of_printed_rates_minus_one": youden == se + sp - 1000,
               "brier": bs / 1000, "constant_rate_brier": render(F(p*n, TOTAL**2)),
               "brier_skill_relative_to_same_sample_constant": render(1 - F(bs, 1000)/F(p*n, TOTAL**2)),
               "grid": {}}
        for mode in modes:
            tps, tns = fixed(se, p, mode), fixed(sp, n, mode)
            po, no = options(se, p, mode), options(sp, n, mode)
            positive_den, negative_den = {x[1] for x in po}, {x[1] for x in no}
            cur = common.setdefault(endpoint, {}).setdefault(mode, [set(range(1,p+1)), set(range(1,n+1))])
            cur[0].intersection_update(positive_den)
            cur[1].intersection_update(negative_den)
            sub = []
            for (a, b), (c, d) in product(po, no):
                if match(a*d+c*b-b*d, b*d, youden, mode):
                    sub.append((b, d, a, c))
            max_total = max((a+b for a,b,_,_ in sub), default=None)
            complete = (tps, tns)
            row["grid"][mode] = {
                "at_full_table1_denominators_tp_tn": complete,
                "at_any_restricted_subset_positive_denominators": sorted(positive_den),
                "at_any_restricted_subset_negative_denominators": sorted(negative_den),
                "individual_row_subset_count_matching_both_rates_and_youden": len(sub),
                "largest_subset": max_total,
                "largest_subset_witnesses_npos_nneg_tp_tn": sorted(
                    [x for x in sub if x[0]+x[1] == max_total]) if max_total else [],
            }
        if endpoint == "gos_6m":
            q = sum(GOS_COUNTS[:2])
            row["gos_1_to_2_sensitivity_analysis"] = {
                mode: [fixed(se, q, mode), fixed(sp, TOTAL-q, mode)] for mode in modes}
        rows.append(row)
    joints = {endpoint:{mode:[sorted(a),sorted(b)] for mode,(a,b) in by_mode.items()}
              for endpoint,by_mode in common.items()}
    matching_at_full = {mode:sum(all(x["grid"][mode]["at_full_table1_denominators_tp_tn"])
                                 for x in rows) for mode in modes}
    c14 = rows[-1]
    assert matching_at_full == {"nearest": 0, "truncation": 0}
    assert all(not x for d in joints.values() for a in d.values() for x in a)
    assert not any(c14["grid"][mode]["at_any_restricted_subset_positive_denominators"] for mode in modes)
    assert ratio_window(F(".539"),57) == [render(F(7,13)),render(F(27,50))]
    return {"gos_6m_score_1_2_3_4_5": GOS_COUNTS, "day14_deaths": DAY14_DEATHS,
            "model_rows":rows, "at_full_table1_denominators_matching_se_and_sp":matching_at_full,
            "common_positive_and_negative_denominators_across_models":joints,
            "crash_ct_14d_sensitivity_adjacent_grid_at_most_57":ratio_window(F(".539"), 57)}

def moment_lattice(n, mu, sd, ddof):
    d = F(1, 200)
    mean, s = F(mu), F(sd)
    sums = [v for v in range(n, 6*n+1) if mean-d <= F(v,n) < mean+d]
    all_q = []
    for a in sums:
        lower = F(a*a,n)+(n-ddof)*(s-d)**2
        upper = F(a*a,n)+(n-ddof)*(s+d)**2
        q = [v for v in range(math.ceil(lower), math.ceil(upper))]
        all_q.append({"sum":a,"possible_q_range_including_rounding":
                      [render(lower),render(upper)],
                      "integers_in_q_range":q, "parity_compatible_q":[v for v in q if (v-a)%2==0]})
    return all_q

def pooled_t(n1,n2,m1,m2,s1,s2):
    pooled=((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)
    return abs(m2-m1)/math.sqrt(pooled*(1/n1+1/n2))

def pearson_two_samples(t):
    (a,b),(c,d)=t
    return F((a+b+c+d)*(a*d-b*c)**2,(a+b)*(c+d)*(a+c)*(b+d))

def lingbi():
    mom = [{"n":n, "printed_mean":mu,"printed_sd":sd,
            "sample_sd":moment_lattice(n,mu,sd,1),
            "population_sd":moment_lattice(n,mu,sd,0)} for n,mu,sd in LINGBI_SCORE]
    for m in mom:
        assert all(not y["parity_compatible_q"] for kind in ("sample_sd","population_sd") for y in m[kind])
    n1,n2 = [x[0] for x in LINGBI_SCORE]
    ct_t = pooled_t(n1,n2,3.05,4.03,.51,.72)
    pt_core = [float(x) for z in LINGBI_PT for x in z]
    pt_t = pooled_t(n1,n2,pt_core[0],pt_core[2],pt_core[1],pt_core[3])
    t_printed = [8.138,2.190]
    cs = {}
    for label, c, p in (("ct", [3.05,4.03,.51,.72],t_printed[0]),
                         ("pt", [pt_core[0],pt_core[2],pt_core[1],pt_core[3]],t_printed[1])):
        vals=[pooled_t(n1,n2,*[v+i*.005 for v,i in zip(c,sign)])
              for sign in product((-1,1), repeat=4)]
        cs[label] = {"center": ct_t if label=="ct" else pt_t,
                     "extrema_from_display_boxes":[min(vals),max(vals)],"printed":p}
    index_se,index_sp = F(31,35),F(61,73)
    yo=index_se+index_sp-1
    assert match(31,35,886) and match(61,73,836) and match(yo.numerator,yo.denominator,721)
    assert not match(yo.numerator,yo.denominator,722)
    hx = pearson_two_samples(HYPERTENSION)
    return {"rotterdam_moment_lattice":mom, "pooled_t_from_table2_rounded_moments":cs,
            "threshold_sensitivity":render(index_se), "threshold_specificity":render(index_sp),
            "youden_from_same_integer_table":render(yo), "printed_youden":.722,
            "hypertension_table1_available_margins":[sum(t) for t in HYPERTENSION],
            "hypertension_table1_pearson":render(hx), "hypertension_approx_p_2sided":math.erfc(math.sqrt(float(hx)/2))}

def xijing():
    n = XIJING_N
    observed = fixed(239, n, "nearest")
    expected_if_integer = fixed(218,n,"nearest")
    assert observed == [138] and expected_if_integer == [126]
    o,e=observed[0],expected_if_integer[0]
    paired_bound = (F(o)-n*(XIJING_PRED+F(1,2000)))**2 / (n*(XIJING_PRED+F(1,2000))*(1-XIJING_PRED-F(1,2000)))
    assert paired_bound > F(138,100)
    usual = pearson_two_samples(((o,n-o),(e,n-e)))
    assert match(usual.numerator,usual.denominator,707)
    return {"validation_size":n,"observed_death_count_if_equally_weighted":o,
            "expected_death_count_if_first_approximated_by_integer":e,
            "hypothetical_independent_equal_size_pearson_statistic":render(usual),
            "independence_1df_tail":math.erfc(math.sqrt(float(usual)/2)),
            "fixed_probabilities_total_count_variance_upper_bound_derived_chisq_min":render(paired_bound)}

def xu():
    a,b,c,d = F(".148"), F(".141"), F(".147"), F(".164")
    return {"6m_gos_new_minus_original_brier":render(a-b),
            "6m_death_new_minus_original_brier":render(c-d)}

def make():
    return dict(zhengzhou=zhengzhou(),lingbi=lingbi(),xijing=xijing(),xu_2022=xu())

def main():
    output = json.dumps(make(), ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--check"]:
        target = Path(__file__).with_name("results.json").read_text(encoding="utf-8")
        if target != output:
            raise SystemExit("comparison of generated and frozen results: different")
        print("MATCH results.json")
    else:
        print(output,end="")

if __name__ == "__main__":
    main()
