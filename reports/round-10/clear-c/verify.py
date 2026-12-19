#!/usr/bin/env python3
"""Recompute the CLEAR-C public aggregate evidence using Python 3 only."""
import json
from fractions import Fraction
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
p, r, all_ = [e["facts"][key] for key in ("prospective", "retrospective", "pooled")]
def pc(n, d):
    return Fraction(n * 100, d)
def dec(v, places=2):
    return (Decimal(v.numerator) / Decimal(v.denominator)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)
combined_crc = p["crc"] + r["confirmed_crc"]
assert p["n"] + r["confirmed_crc"] + r["other_gi_or_other_cancer"] == all_["n"]
hits = [n for n in range(combined_crc + 1)
        if dec(pc(n, combined_crc)) == Decimal(str(all_["reported_crc_sens_pct_regulator"]))]
assert combined_crc == 605 and hits == [578]
retro_hits = hits[0] - p["crc_detected"]
assert retro_hits == 407
assert dec(pc(p["crc_detected"], p["crc"])) == Decimal("91.94")
precursor_false_negative_for_acn = p["acn_precursor"] - p["acn_precursor_detected"]
non_acn_true_negative = p["non_acn"] - p["non_acn_positive"]
crc_fn = p["crc"] - p["crc_detected"]
test_neg = non_acn_true_negative + precursor_false_negative_for_acn + crc_fn
acn_detected = p["crc_detected"] + p["acn_precursor_detected"]
d = dict(
    prospective_CRC_sensitivity=pc(p["crc_detected"], p["crc"]),
    retrospective_CRC_sensitivity=pc(retro_hits, r["confirmed_crc"]),
    combined_CRC_sensitivity=pc(hits[0], combined_crc),
    combined_minus_prospective_pp=pc(hits[0], combined_crc) - pc(p["crc_detected"], p["crc"]),
    retrospective_share_of_CRC_cases_pct=pc(r["confirmed_crc"], combined_crc),
    retrospective_share_of_all_evaluable_pct=pc(all_["n"] - p["n"], all_["n"]),
    prospective_CRC_prevalence=pc(p["crc"], p["n"]),
    combined_CRC_prevalence=pc(combined_crc, all_["n"]),
    prospective_precursor_sensitivity=pc(p["acn_precursor_detected"], p["acn_precursor"]),
    prospective_CRC_NPV=pc(test_neg - crc_fn, test_neg),
    prospective_ACN_NPV=pc(non_acn_true_negative, test_neg),
    prospective_ACN_PPV=pc(acn_detected, acn_detected + p["non_acn_positive"]),
    prospective_ACN_specificity=pc(non_acn_true_negative, p["non_acn"]),
)
assert (test_neg, test_neg - crc_fn, acn_detected, non_acn_true_negative) == (3360, 3345, 409, 3208)
assert dec(d["prospective_CRC_NPV"], 1) == Decimal("99.6")
assert dec(d["prospective_ACN_NPV"], 1) == Decimal("95.5")
assert dec(d["prospective_ACN_PPV"], 1) == Decimal("46.2")
assert dec(d["prospective_precursor_sensitivity"], 1) == Decimal("63.5")
print("combined CRC:", hits[0], "/", combined_crc, "retrospective CRC:", retro_hits, "/", r["confirmed_crc"])
for key, value in d.items():
    print(key, dec(value, 6))
