#!/usr/bin/env python3
"""Reproduce audit using public aggregate values from sources.json; standard library only."""
from fractions import Fraction as F
from math import comb, erfc, sqrt
import json

# Entries are (TP, FN, TN, FP); percentages are strings to retain print precision.
LI_PRINT = {
    "IEE": ("80.00", "98.68", "93.33", "95.51", "95.16", ".832"),
    "WLE": ("51.42", "96.69", "78.26", "89.57", "88.17", ".554"),
}
LI_TOTAL, LI_POS = 193, 41
LI_TP = {"IEE": 28, "WLE": 18}
LI_NATIVE_SUBTYPE = {"squamous": 14, "nonsquamous": 27, "nonsquamous_type_v": 14,
                     "nonsquamous_false_negative": 7, "nonsquamous_obscured": 6}
FAN_PRINT = {
    "NBI": ("92.7", "98.6", "95", "98", "97.3"),
    "WLE": ("70.7", "97.3", "87.9", "92.3", "91.5"),
}
FAN_P_PRINT = {"sensitivity": ".020", "specificity": ".684", "accuracy": ".416",
              "PPV": ".400", "NPV": ".032"}
FENG_PRINT = ("90.6", "80.0", "82.9", "88.9", "85.5")
CHENG_PRINT = {"train": ("85.7", "96.5"), "validate": ("81.4", "90.8")}
KEYS = ("Se", "Sp", "PPV", "NPV", "accuracy", "kappa")


def metrics(c):
    tp, fn, tn, fp = c
    p, n = tp + fn, tn + fp
    pp, pn = tp + fp, tn + fn
    tot = p + n
    po = F(tp + tn, tot)
    pe = F(p * pp + n * pn, tot * tot)
    return F(tp, p), F(tn, n), F(tp, pp), F(tn, pn), po, (po - pe) / (1 - pe)


def print_scaled(target):
    return 10**len(target.split(".")[1]) if "." in target else 1


def matches(x, target, mult=100, truncate=False):
    scale = print_scaled(target)
    printed = int(F(target) * scale)
    scaled = x * mult * scale + (0 if truncate else F(1,2))
    return scaled.numerator // scaled.denominator == printed


def listed(c):
    vals = metrics(c)
    return {"TP_FN_TN_FP": list(c),
            "positive_negative": [sum(c[:2]), sum(c[2:])],
            "rates_percent_or_kappa": {k: float(x * (100 if j < 5 else 1))
                                       for j, (k, x) in enumerate(zip(KEYS, vals))}}


def li_search(mode, use_truncation_for_sens=False, force_n=None):
    """Use the published detected-positive numerator and bound supports by 41/152."""
    tp = LI_TP[mode]
    target = LI_PRINT[mode]
    out = []
    for p in range(tp, LI_POS + 1):
        if not matches(F(tp, p), target[0], truncate=use_truncation_for_sens):
            continue
        for n in range(1, LI_TOTAL - LI_POS + 1):
            if force_n is not None and n != force_n:
                continue
            for fp in range(n + 1):
                if not matches(F(tp, tp + fp), target[2]):
                    continue
                c = (tp, p - tp, n - fp, fp)
                if not c[1] + c[2]:
                    continue
                vals = metrics(c)
                if all(matches(x, t, mult=100 if j < 5 else 1,
                               truncate=(j == 0 and use_truncation_for_sens))
                       for j, (x, t) in enumerate(zip(vals, target))):
                    out.append(list(c))
    return out


def li_comparison(c, mode):
    return {k: round(float(x * (100 if j < 5 else 1) - F(t)), 10)
            for j, (k, x, t) in enumerate(zip(KEYS, metrics(c), LI_PRINT[mode]))}


def fixed_n_search(n, target):
    """Choose p and the two correct counts under one binary evaluation."""
    hits = []
    for p in range(1, n):
        q = n - p
        tps = [t for t in range(p + 1) if matches(F(t, p), target[0])]
        tns = [t for t in range(q + 1) if matches(F(t, q), target[1])]
        for tp in tps:
            for tn in tns:
                c = (tp, p - tp, tn, q - tn)
                if tp + c[3] and tn + c[1] and all(matches(x, t)
                  for x, t in zip(metrics(c), target)):
                    hits.append(list(c))
    return hits


def paired(n, a, b):
    """Enumerate all possible numbers of paired successes from fixed marginals."""
    values = []
    for both in range(max(0, a + b - n), min(a, b) + 1):
        x, y = a - both, b - both
        d = x + y
        exact = F(1) if not d else min(F(1), F(2 * sum(comb(d, i)
                        for i in range(min(x, y) + 1)), 2**d))
        values.append({"both_correct": both, "first_only": x, "second_only": y,
                       "exact_p": float(exact), "exact_fraction": str(exact),
                       "chi_square_uncorrected_p": 1 if not d
                            else erfc(abs(x-y) / sqrt(2*d)),
                       "chi_square_continuity_corrected_p": 1 if not d
                            else erfc(max(0, abs(x-y)-1) / sqrt(2*d))})
    return values


def grid(target, nmax, trunc=False):
    return [[k, n] for n in range(1, nmax + 1) for k in range(n + 1)
            if matches(F(k, n), target, truncate=trunc)]


def main():
    li = {"IEE": [28, 7, 149, 2], "WLE": [18, 17, 146, 5]}
    neighbors = {"IEE": [28, 7, 150, 2], "WLE": [18, 17, 147, 5]}
    ordinary = {mode: li_search(mode) for mode in li}
    mixed = {mode: li_search(mode, use_truncation_for_sens=(mode == "WLE"))
             for mode in li}
    assert ordinary == {"IEE": [li["IEE"]], "WLE": []}
    assert all(mixed[m] == [li[m]] for m in li)
    assert all(not li_search(m, use_truncation_for_sens=(m == "WLE"), force_n=152)
               for m in li)
    full = {}
    for mode, c in li.items():
        tp, fn, tn, fp = c
        add_pos, add_neg = LI_POS - tp - fn, LI_TOTAL - LI_POS - tn - fp
        full[mode] = {
            "difference_from_full_positive_fraction_pp":
                float(100 * (F(tp, tp + fn) - F(tp, LI_POS))),
            "hypothetical_full_coverage_sens_percent":
                [float(100 * F(x, LI_POS)) for x in (tp, tp + add_pos)],
            "hypothetical_full_coverage_spec_percent":
                [float(100 * F(x, LI_TOTAL - LI_POS)) for x in (tn, tn + add_neg)],
            "hypothetical_full_coverage_accuracy_percent":
                [float(100 * F(x, LI_TOTAL)) for x in (tp + tn, tp + tn + add_pos + add_neg)],
        }
    assert LI_NATIVE_SUBTYPE["squamous"] + LI_NATIVE_SUBTYPE["nonsquamous"] == LI_POS
    assert sum(LI_NATIVE_SUBTYPE[k] for k in ("nonsquamous_type_v", "nonsquamous_false_negative",
                "nonsquamous_obscured")) == LI_NATIVE_SUBTYPE["nonsquamous"]
    fan = {mode: fixed_n_search(188, t) for mode, t in FAN_PRINT.items()}
    assert fan == {"NBI": [[38,3,145,2]], "WLE": [[29,12,143,4]]}
    a, b = fan["NBI"][0], fan["WLE"][0]
    accuracies = (a[0]+a[2], b[0]+b[2])
    fan_pairs = {"accuracy": paired(188,*accuracies),
                 "sensitivity": paired(41,a[0],b[0]), "specificity": paired(147,a[2],b[2])}
    ps = [row["exact_p"] for row in fan_pairs["accuracy"]]
    cc = [row["chi_square_continuity_corrected_p"] for row in fan_pairs["accuracy"]]
    assert max(ps) < float(FAN_P_PRINT["accuracy"])
    cheng = {}
    for stage, pp in CHENG_PRINT.items():
        for method, trunc in (("rounded",False),("truncated",True)):
            a, b = (grid(t, 120, trunc) for t in pp)
            assert a and b
            least_n = a[0][1] + b[0][1]
            choices = [[p[0],p[1],n[0],n[1]] for p in a for n in b
                       if (p[1] <= 22 and n[1] <= 40) or (p[1] <= 40 and n[1] <= 22)]
            cheng[stage+"_"+method] = {"per_rate_first_numerator_denominator": [a[0],b[0]],
                                        "minimum_total": least_n,
                                        "allowed_by_either_class_orientation": choices}
    assert [cheng[x]["minimum_total"] for x in ("train_rounded","train_truncated",
           "validate_rounded","validate_truncated")] == [64,36,108,114]
    assert all(not cheng["validate_"+m]["allowed_by_either_class_orientation"]
               for m in ("rounded","truncated"))
    feng = (29,3,24,6)
    assert all(matches(x,t) for x,t in zip(metrics(feng),FENG_PRINT))
    ni = (40,5,55,4)
    assert all(matches(x,t) for x,t in zip(metrics(ni),("88.9","93.2")))
    print(json.dumps({
        "li_2025": {"conditional": {m: listed(c) for m,c in li.items()},
                    "ordinary_candidates": ordinary, "conditional_candidates": mixed,
                    "nearby_35_positive_152_negative": {m: listed(c) for m,c in neighbors.items()},
                    "nearby_minus_print_pp_or_kappa": {m:li_comparison(c,m) for m,c in neighbors.items()},
                    "conditional_minus_print_pp_or_kappa": {m:li_comparison(c,m) for m,c in li.items()},
                    "hypothetical_carry_all_to_193": full,
                    "published_total_detection_percent": {m:float(100*F(t,LI_POS)) for m,t in LI_TP.items()},
                    "nonsquamous_type_V_percent_with_denominators_41_27_21":
                        [float(100*F(14,n)) for n in (41,27,21)]},
        "fan_2021": {"five_rate_exact_print_candidates": fan,
                     "rates": {m:listed(c[0]) for m,c in fan.items()},
                     "accuracy_exact_mcnemar_span": [min(ps),max(ps)],
                     "accuracy_continuity_corrected_mcnemar_span": [min(cc),max(cc)],
                     "pairing_possibilities": fan_pairs,
                     "printed_p_tokens": FAN_P_PRINT},
        "cheng_2025": cheng, "feng_2026_positive_control": listed(feng),
        "ni_2011_original_larynx_positive_control": listed(ni),
    }, ensure_ascii=False, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()
