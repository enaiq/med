#!/usr/bin/env python3
"""Audit published aggregate diagnostic evidence; no network or person records."""
import json
from fractions import Fraction as F
from pathlib import Path

a = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf8"))

def bounds(t, literal=False):
    digits = len(t.partition(".")[2])
    w = F(1, 2 * 10 ** (max(digits, 1) if literal else 2))
    return max(F(0), F(t) - w), min(F(1), F(t) + w)

def fits(x, b):
    return b[0] <= x and (x < b[1] or x == b[1] == 1)

def ceil(x):
    return -(-x.numerator // x.denominator)

def integers(d, b):
    # Rounding bins are half-open except when clipped at probability one.
    stop = d + 1 if b[1] == 1 else ceil(b[1] * d)
    return range(ceil(b[0] * d), stop)

def rates(tp, fp, tn, fn):
    return [F(tp, tp + fn), F(tn, tn + fp), F(tn, tn + fn), F(tp, tp + fp)]

def odds(x):
    return None if x == 1 else x / (1 - x)

def prod(x, y):
    if x is None or y is None:
        return None
    return x * y

def dor_bounds(x, y):
    return [prod(odds(x[i]), odds(y[i])) for i in range(2)]

def disjoint(x, y):
    return (x[1] is not None and y[0] is not None and x[1] < y[0]) or (
        y[1] is not None and x[0] is not None and y[1] < x[0]
    )

def floats(seq):
    return [None if v is None else round(float(v), 9) for v in seq]

def compatible(n, b, only_pos=None):
    total = 0
    positives = []
    for pos in range(1, n) if only_pos is None else (only_pos,):
        neg = n - pos
        count = 0
        for tp in integers(pos, b[0]):
            fn = pos - tp
            for tn in integers(neg, b[1]):
                fp = neg - tn
                if tp + fp and tn + fn and fits(F(tn, tn + fn), b[2]) and fits(F(tp, tp + fp), b[3]):
                    count += 1
        if count:
            total += count
            positives.append(pos)
    return total, positives

def predict(se, sp, risk):
    return [sp * (1 - risk) / (sp * (1 - risk) + (1 - se) * risk),
            se * risk / (se * risk + (1 - sp) * (1 - risk))]

def pos_range(n, se, sp, pos):
    neg = n - pos
    tr = []
    for tp in integers(pos, bounds(se, literal=True)):
        for tn in integers(neg, bounds(sp, literal=True)):
            tr.append([tp, tn, *rates(tp, neg - tn, tn, pos - tp)[2:]])
    return {"positive": pos, "negative": neg, "compatible_tables": len(tr),
            "TP": sorted(set(r[0] for r in tr)), "TN": sorted(set(r[1] for r in tr)),
            "NPV": floats([min(r[2] for r in tr), max(r[2] for r in tr)]),
            "PPV": floats([min(r[3] for r in tr), max(r[3] for r in tr)])}

tab = a["network_table1"]
rows = {}
matched50 = []
zero2 = []
zeroL = []
impossible2 = []
impossibleL = []
no_common2 = []
no_commonL = []
for study in tab:
    n = study["n"]
    label = study["study"]
    common2 = set(range(1, n))
    commonL = set(range(1, n))
    for row in study["rows"]:
        tag = label + " | " + row["test"]
        r = row["rates"]
        b = [bounds(x) for x in r]
        literal_b = [bounds(x, literal=True) for x in r]
        p50 = predict(*map(F, r[:2]), F(1, 2))
        if all(fits(v, k) for v, k in zip(p50, b[2:])):
            matched50.append(tag)
        c, pos = compatible(n, b)
        common2.intersection_update(pos)
        cl, posl = compatible(n, literal_b)
        commonL.intersection_update(posl)
        dse, dp = dor_bounds(*b[:2]), dor_bounds(*b[2:])
        dse_l, dp_l = dor_bounds(*literal_b[:2]), dor_bounds(*literal_b[2:])
        if c == 0:
            zero2.append(tag)
        if cl == 0:
            zeroL.append(tag)
        if disjoint(dse, dp):
            impossible2.append(tag)
        if disjoint(dse_l, dp_l):
            impossibleL.append(tag)
        rows[tag] = {"published_n": n, "center_50pct_NPV_PPV": floats(p50),
                     "2decimal_compatible_tables": c, "2decimal_possible_P": pos,
                     "literal_compatible_tables": cl, "literal_possible_P_min_max": [min(posl), max(posl)] if posl else [],
                     "DOR_Se_Sp": floats(dse), "DOR_NPV_PPV": floats(dp)}
    if not common2:
        no_common2.append(label)
    if not commonL:
        no_commonL.append(label)
    if label == "de la Taille":
        taille_common_2decimal = sorted(common2)

n_total = sum(s["n"] for s in tab)
n_readout_sum = sum(s["n"] * len(s["rows"]) for s in tab)
source_ng = a["Ng_primary"]
ng = {name: floats(rates(*source_ng[name])) for name in ("pca3_cells", "psa_cells")}
ng["positive_rate"] = float(F(source_ng["target_positive"], source_ng["informative"]))
ng["noninformative"] = source_ng["entered_initial_biopsy"] - source_ng["informative"]
taille = a["de_la_Taille_primary"]
tail_reports = pos_range(taille["evaluable"], taille["Se"], taille["Sp"], taille["target_positive"])
tail_reports["network_common_2decimal_P"] = taille_common_2decimal
epi = a["EPI_primary"]
epi_first = epi["initial"]
epi_repeat = epi["repeat"]
pro = a["PROGENSA_PMA"]
p = rates(*pro["cells"])
out = {
    "network": {
        "studies": len(tab), "test_rows": len(rows), "printed_abstract_N": a["network_abstract_n"],
        "sum_of_16_table_N": n_total, "abstract_minus_sum_N": a["network_abstract_n"] - n_total,
        "N_multiplied_by_test_rows_sum": n_readout_sum, "both_50pct_predictive_values_count": len(matched50),
        "both_50pct_predictive_values": matched50, "no_matrix_two_decimals": zero2,
        "no_matrix_literal_precision": zeroL, "no_common_positive_n_two_decimals": no_common2,
        "no_common_positive_n_literal_precision": no_commonL,
        "disjoint_DOR_two_decimals": impossible2, "disjoint_DOR_literal_precision": impossibleL,
        "per_row": rows
    },
    "Ng_primary": ng,
    "de_la_Taille_primary": tail_reports,
    "ExoDx": {
        "initial": {"n_primary": epi_first["n"], "n_network_table1": epi_first["n"],
                    "n_pumch_review": epi_first["n_pumch_review"],
                    "published_threshold_primary": epi_first["threshold_primary"],
                    "published_threshold_network": epi_first["threshold_network"],
                    "primary_minus_network_NPV_percentage_points": round((epi_first["npv_primary"] - epi_first["npv_network"]) * 100, 6),
                    "avoid_all_fraction": epi_first["avoids_all"],
                    "residual_biopsies_fraction_if_applied": round(1 - epi_first["avoids_all"], 6),
                    "avoid_unnecessary_fraction": epi_first["avoids_unnecessary"],
                    "network_table1_GG2plus_sum": sum(epi_first["nma_grade_2plus_counts"]),
                    "predicted_GG2plus_count_if_common_literal_rule": rows["McKiernan | EPI"]["literal_possible_P_min_max"]
                   },
        "repeat": {
            "risk_rule_deferred_total": float(F(epi_repeat["deferred"], epi_repeat["n"])),
            "risk_rule_deferred_unnecessary": float(F(epi_repeat["deferred"] - epi_repeat["deferred_high_grade"], epi_repeat["n"] - epi_repeat["high_grade"])),
            "GG2plus_missed_share_of_all": float(F(epi_repeat["deferred_high_grade"], epi_repeat["n"])),
            "GG2plus_missed_share_of_GG2plus": float(F(epi_repeat["deferred_high_grade"], epi_repeat["high_grade"])),
            "NPV_for_deferred": float(F(epi_repeat["deferred"] - epi_repeat["deferred_high_grade"], epi_repeat["deferred"]))
        }
    },
    "PROGENSA_PMA": {"Se_Sp_NPV_PPV": floats(p), "repeat_biopsy_population_N": sum(pro["cells"]),
                      "score_below_25": pro["cells"][2] + pro["cells"][3]}
}
assert n_total == 4913 and len(rows) == 34 and n_readout_sum == 10432 and len(matched50) == 17
assert "Roobol | PSA" in impossibleL and len(zero2) == 8 and len(zeroL) == 8
assert sum(source_ng["pca3_cells"]) == sum(source_ng["psa_cells"]) == source_ng["informative"] == 41
assert taille_common_2decimal == list(range(256, 261))
print(json.dumps(out, ensure_ascii=False, indent=2, sort_keys=True))
