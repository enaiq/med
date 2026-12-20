#!/usr/bin/env python3
"""R117 supplemental STAS–OS aggregate check. Standard library, offline."""
import json
from math import erfc, exp, log, sqrt

# Labelled log HR and SE as printed in Shen et al., Figure 5, STAS for OS.
SHEN = {"Oki": (.4700, .6482), "Gow": (.7372, .9128), "Yoon": (.9167, .5423)}
# Original univariable STAS OS source rows (HR, lower CI, upper CI).
LEE = (2.501, .864, 7.320)
YOON = (2.501, .864, 7.239)
GOW = (2.09, .35, 12.53)
# Zhao Table 2 univariate STAS OS (two decimal HR and CI, 3 decimal P).
ZHAO_HR_CI_P = (2.23, 1.16, 4.26, .015)


def r10(x):
    return round(x, 10)


def from_original(r):
    h, low, high = r
    return log(h), (log(high) - log(low)) / 3.92


def pool(rows):
    weights = {name: 1.0 / s ** 2 for name, (b, s) in rows.items()}
    W = sum(weights.values())
    b = sum(weights[name] * row[0] for name, row in rows.items()) / W
    s = 1.0 / sqrt(W)
    q = sum(weights[name] * (row[0] - b) ** 2 for name, row in rows.items())
    return {"HR": r10(exp(b)), "CI95": [r10(exp(b - 1.96 * s)), r10(exp(b + 1.96 * s))],
            "two_sided_P": r10(erfc(abs(b/s)/sqrt(2.0))), "log_SE": r10(s), "Q": r10(q),
            "I2_fraction": r10(max(0.0, 1.0 - (len(rows) - 1)/q)) if q else 0.0,
            "weights_percent": {k: r10(100 * v / W) for k, v in weights.items()}}


def leave_one_rounded_bound(deleted):
    # Outward decimal rounding deliberately ignores correlation between the
    # published point and interval constraints: outer rectangle, weaker bound.
    W_lo = (3.92 / log(4.265 / 1.155)) ** 2
    W_hi = (3.92 / log(4.255 / 1.165)) ** 2
    pooled_b_lo, pooled_b_hi = log(2.225), log(2.235)
    b, s = from_original(deleted)
    d = 1 / (s*s)
    assert W_lo > 2*d and pooled_b_lo > 0 and b > 0
    # z is positive; derivatives w.r.t W and pooled b both positive.
    z_lo = (W_lo*pooled_b_lo - d*b)/sqrt(W_lo-d)
    z_hi = (W_hi*pooled_b_hi - d*b)/sqrt(W_hi-d)
    assert z_lo > 0
    return {"z_outer_range": [r10(z_lo), r10(z_hi)],
            "two_sided_P_outer_range": [r10(erfc(z_hi/sqrt(2))), r10(erfc(z_lo/sqrt(2)))]}


def main():
    lrow, yrow = from_original(LEE), from_original(YOON)
    oki = SHEN["Oki"]
    all_three = pool({"Lee": lrow, "Yoon": yrow, "Oki": oki})
    printed_tuple = (round(all_three["HR"], 2), *(round(x, 2) for x in all_three["CI95"]),
                     round(all_three["two_sided_P"], 3))
    assert printed_tuple == ZHAO_HR_CI_P
    leep, yoonp = pool({"Lee": lrow, "Oki": oki}), pool({"Yoon": yrow, "Oki": oki})
    zdrop, ydrop = leave_one_rounded_bound(YOON), leave_one_rounded_bound(LEE)
    assert min(leep["two_sided_P"], yoonp["two_sided_P"],
               zdrop["two_sided_P_outer_range"][0], ydrop["two_sided_P_outer_range"][0]) > .05
    sh = pool(SHEN)
    assert (round(sh["HR"], 2), *(round(x, 2) for x in sh["CI95"]),
            round(sh["two_sided_P"], 2)) == (2.08, .99, 4.37, .05)
    assert {k:round(v,1) for k,v in sh["weights_percent"].items()} == {"Oki":34.1,"Gow":17.2,"Yoon":48.7}
    return {"Zhao_paper_level_fixed_replication": all_three,
            "Overlapping_parent_nominal_weight_percent": r10(sum(all_three["weights_percent"][k] for k in ("Lee","Yoon"))),
            "Single_parent_Lee_Oki": leep, "Single_parent_Yoon_Oki": yoonp,
            "Zhao_rounding_only_retain_Lee": zdrop, "Zhao_rounding_only_retain_Yoon": ydrop,
            "Shen_OS_figure5_official_logHR_SE": SHEN, "Shen_OS_figure5_replication": sh,
            "Gow_original_Table3_univariable_OS_HR_CI": GOW,
            "Gow_original_STAS_graded_n": 57,
            "source_original_univariable_OS_HR_CI": {"Lee":LEE,"Yoon":YOON}}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
