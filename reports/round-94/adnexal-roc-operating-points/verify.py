#!/usr/bin/env python3
"""Recompute aggregate lesion-level metrics and two checkpoints on the published ROC."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from itertools import permutations
from math import erfc, sqrt
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen

from PIL import Image

FIGURE_URL = "https://chaosheng.cma-cmc.com.cn/article/2024/1672-6448/34074/images/1672-6448-21-05-006-F004.jpg"
FIGURE_SHA256 = "36565dc3b16d0e0486897ba50d78eff19440ba73a6fa18f841bf2300b3265012"
POS, NEG = 138, 139
X0, X1, Y0, Y1 = 117.5, 782.0, 687.5, 18.5
PRINT24 = {
    "IOTA": ("99.3", "87.8", "88.96", "99.19"),
    "GI-RADS": ("87.0", "90.6", "77.40", "99.00"),
    "O-RADS": ("96.4", "90.6", "91.21", "96.18"),
}
CELLS23 = [(3, 261), (2, 52), (32, 35), (51, 5)]


def match(v, printed, scale):
    if v is None:
        return False
    q = F(printed)
    tol = F(1, 2 * 10 ** len(printed.partition(".")[2]))
    return q - tol <= v * scale < q + tol


def ro(v):
    return round(float(v), 10)


def quotient(a, b):
    return F(a, b) if b else None


def metrics(tp, fp, fn, tn):
    se, sp = F(tp, tp + fn), F(tn, fp + tn)
    return {
        "sensitivity": se, "specificity": sp,
        "PPV": quotient(tp, tp + fp), "NPV": quotient(tn, tn + fn),
        "accuracy": F(tp + tn, tp + fp + fn + tn),
        "Youden": se + sp - 1, "LR_positive": quotient(se, 1 - sp),
        "LR_negative": quotient(1 - se, sp),
    }


def matrix_dict(row):
    tp, fp, fn, tn = row
    m = metrics(*row)
    cols = ("sensitivity", "specificity", "PPV", "NPV", "accuracy")
    return {
        "TP_FP_FN_TN": list(row),
        "percent": {k: ro(m[k] * 100) if m[k] is not None else None for k in cols},
        "Youden": ro(m["Youden"]),
        "LR_positive": ro(m["LR_positive"]) if m["LR_positive"] is not None else None,
        "LR_negative": ro(m["LR_negative"]) if m["LR_negative"] is not None else None,
    }


def candidates(a, b, by):
    out = []
    fields = ("sensitivity", "specificity") if by == "rates" else ("PPV", "NPV")
    for tp in range(POS + 1):
        fn = POS - tp
        for tn in range(NEG + 1):
            fp = NEG - tn
            m = metrics(tp, fp, fn, tn)
            if match(m[fields[0]], a, 100) and match(m[fields[1]], b, 100):
                out.append((tp, fp, fn, tn))
    return out


def from_ppv(se, sp, ppv):
    return ppv * (1 - sp) / (se * (1 - ppv) + ppv * (1 - sp))


def from_npv(se, sp, npv):
    return sp * (1 - npv) / (npv * (1 - se) + sp * (1 - npv))


def auc_polygon(points, pos, neg):
    return F(sum((fp2 - fp1) * (tp1 + tp2)
                 for (fp1, tp1), (fp2, tp2) in zip(points, points[1:])), 2 * pos * neg)


def auc_bins(bins):
    u2 = neg = 0
    for p, n in bins:
        u2 += p * (2 * neg + n)
        neg += n
    return F(u2, 2), F(u2, 2 * sum(p for p, _ in bins) * neg)


def pearson(tp, fp, fn, tn):
    n = tp + fp + fn + tn
    return F(n * (tp * tn - fp * fn)**2, (tp + fp) * (fn + tn) * (tp + fn) * (fp + tn))


def line_fit(points):
    n = len(points)
    xs = sum(x for x, _ in points)
    ys = sum(y for _, y in points)
    sq = sum(x * x for x, _ in points)
    xy = sum(x * y for x, y in points)
    slope = (n * xy - xs * ys) / (n * sq - xs * xs)
    offset = (ys - slope * xs) / n
    return slope, offset, max(abs(y - slope * x - offset) for x, y in points)


def figure(raw):
    assert sha256(raw).hexdigest() == FIGURE_SHA256, "Freeze the published JPEG before comparing pixels"
    im = Image.open(BytesIO(raw)).convert("RGB")
    assert im.size == (827, 779)

    def gi(rgb):
        r, g, b = rgb
        return g - r > 16 and b - r > 9 and g >= b - 3

    def orads(rgb):
        r, g, b = rgb
        return r - g > 25 and b - g > 8 and b > 90

    def iota(rgb):
        r, g, b = rgb
        return b - r > 28 and g - r > 21 and b - g > 15

    def ys(x, low, high, color):
        return [y for y in range(low, high + 1) if color(im.getpixel((x, y)))]

    def xp(fp):
        return X0 + (X1 - X0) * fp / NEG

    def yp(tp):
        return Y0 - (Y0 - Y1) * tp / POS

    def rate(y):
        return (Y0 - y) / (Y0 - Y1)

    across = [y for x in range(175, 185) for y in ys(x, 275, 312, gi)]
    pink_hit = [y for x in (179, 180) for y in ys(x, 38, 47, orads)]
    fit_g = [(x, median(z)) for x in range(170, 301, 2) if (z := ys(x, 30, 320, gi))]
    fit_i = [(x, median(z)) for x in range(130, 181, 2) if (z := ys(x, 150, 602, iota))]
    gs, gt, gr = line_fit(fit_g)
    ins, it, ir = line_fit(fit_i)

    stated_gi = [xp(13), yp(120)]
    implied_gi = [xp(40), yp(137)]
    orads_pos = [xp(13), yp(133)]
    iota_pos = [xp(17), yp(137)]
    assert across and pink_hit
    assert max(across) < 315 and min(across) > 273
    assert not any(ys(x, 96, 116, gi) for x in range(175, 185))
    assert min(pink_hit) - 2 <= orads_pos[1] <= max(pink_hit) + 2
    assert abs(gs * implied_gi[0] + gt - implied_gi[1]) < 3
    # Infer blue's rendered left line by intersecting it with its candidate plateau y.
    assert abs((iota_pos[1] - it) / ins - iota_pos[0]) < 3

    inflections = []
    for first_positive in range(138):
        points = [(0, 0), (0, first_positive), (40, 137), (139, 138)]
        ar = auc_polygon(points, POS, NEG)
        if match(ar, "0.910", 1):
            inflections.append({"vertices_FP_TP": points, "AUC": ro(ar),
                                "left_vertex_y_residual_px": ro(abs(yp(first_positive) - (gs * X0 + gt)))})
    assert [x["vertices_FP_TP"][1] for x in inflections] == [(0, 55)]
    assert inflections[0]["left_vertex_y_residual_px"] < 5

    return {
        "size_width_height": list(im.size),
        "frame_x0_x1_y0_y1": [X0, X1, Y0, Y1],
        "GI_dark_green_y_range_at_x175_184": [min(across), max(across)],
        "GI_sensitivity_interval_from_rendered_line_at_x175_184": [ro(rate(max(across))), ro(rate(min(across)))],
        "GI_table_sensitivity_specificity_projects_to_pixel": [ro(x) for x in stated_gi],
        "GI_PPV_NPV_projects_to_pixel": [ro(x) for x in implied_gi],
        "GI_green_fit_y_at_PPV_NPV_x": ro(gs * implied_gi[0] + gt),
        "GI_green_fit_max_residual_px": ro(gr),
        "GI_green_fit_columns_count": len(fit_g),
        "GI_green_fit_left_y": ro(gs * X0 + gt),
        "GI_polygon_candidate_with_rounded_AUC": inflections,
        "GI_polygon_maximum_Youden": ro(max(F(tp, POS) - F(fp, NEG) for fp, tp in inflections[0]["vertices_FP_TP"])),
        "O_RADS_pink_y_range_at_x179_180": [min(pink_hit), max(pink_hit)],
        "O_RADS_rates_projects_to_pixel": [ro(x) for x in orads_pos],
        "IOTA_rates_projects_to_pixel": [ro(x) for x in iota_pos],
        "IOTA_blue_fit_x_at_candidate_plateau_y": ro((iota_pos[1] - it) / ins),
        "IOTA_blue_fit_max_residual_px": ro(ir),
    }



def placements(bins):
    """Grouped placement values, in ascending order for each binary outcome."""
    ps = ns = u2 = 0
    vpos, vneg = [], []
    for p, n in bins:
        high_halfwin = 2 * ns + n
        if p:
            vpos.append((p, high_halfwin / (2 * NEG)))
        if n:
            vneg.append((n, (2 * (POS - ps) - p) / (2 * POS)))
        u2 += p * high_halfwin
        ps += p
        ns += n
    assert (ps, ns) == (POS, NEG)
    return u2, vpos, vneg[::-1]


def cross_product(l, r):
    """Sum of products matching two ordered multiplicity lists."""
    i = j = 0
    cp, cn = l[0][0], r[0][0]
    v = 0.
    while i < len(l) and j < len(r):
        a = min(cp, cn)
        v += a * l[i][1] * r[j][1]
        cp -= a
        cn -= a
        if not cp:
            i += 1
            if i < len(l):
                cp = l[i][0]
        if not cn:
            j += 1
            if j < len(r):
                cn = r[j][0]
    assert (i, j) == (len(l), len(r))
    return v


def mean_difference_var_bounds(l, r, delta, n):
    constant = (sum(a * b * b for a, b in l) + sum(a * b * b for a, b in r) - n * delta * delta)
    return tuple((constant - 2 * cross_product(l, q)) / (n * (n - 1)) for q in (r, r[::-1]))


def paired_z_bounds(x, y):
    ux, vx, wx = x
    uy, vy, wy = y
    delta = (ux - uy) / (2 * POS * NEG)
    a, b = mean_difference_var_bounds(vx, vy, delta, POS)
    c, d = mean_difference_var_bounds(wx, wy, delta, NEG)
    assert delta > 0 and a + c > 0
    return delta / sqrt(b + d), delta / sqrt(a + c)


def exact_paired_envelope():
    # Positive control: tied group weights must agree with all permutations of a toy table.
    l = [(2, .1), (1, .6), (1, .9)]
    r = [(1, .2), (2, .4), (1, .7)]
    lvec = tuple(b for a, b in l for _ in range(a))
    rvec = tuple(b for a, b in r for _ in range(a))
    dots = [sum(x * y for x, y in zip(lvec, q)) for q in permutations(rvec)]
    assert abs(max(dots) - cross_product(l, r)) < 1e-12
    assert abs(min(dots) - cross_product(l, r[::-1])) < 1e-12

    iota = placements([(1, 122), (137, 17)])
    gi = placements([(1, 99), (82, 40), (55, 0)])
    assert match(F(iota[0], 2 * POS * NEG), "0.935", 1)
    assert match(F(gi[0], 2 * POS * NEG), "0.910", 1)
    count = 0
    extremes = [[float("inf"), -float("inf")], [float("inf"), -float("inf")]]
    witnesses = [[None, None], [None, None]]
    for p5 in range(134):
        for n5 in range(14):
            p4, n4 = 133 - p5, 13 - n5
            for p3 in range(6):
                for n3 in range(127):
                    p2, n2 = 5 - p3, 126 - n3
                    u2 = p2*n2 + p3*(2*n2+n3) + p4*(252+n4) + p5*(2*(139-n5)+n5)
                    if not 9795 * (2*POS*NEG) <= 10000*u2 < 9805 * (2*POS*NEG):
                        continue
                    bins = [(p2, n2), (p3, n3), (p4, n4), (p5, n5)]
                    o = placements(bins)
                    assert o[0] == u2
                    count += 1
                    for k, other in enumerate((iota, gi)):
                        lo, hi = paired_z_bounds(o, other)
                        if lo < extremes[k][0]:
                            extremes[k][0] = lo
                            witnesses[k][0] = bins
                        if hi > extremes[k][1]:
                            extremes[k][1] = hi
                            witnesses[k][1] = bins
    assert count == 2656
    assert extremes[0][1] < 5.085
    assert extremes[1][0] > 3.065
    a, b = paired_z_bounds(iota, gi)
    return {
        "O_RADS_matched_ordinal_tables": count,
        "O_RADS_ordinal_tables_tested": 134 * 14 * 6 * 127,
        "O_vs_IOTA_full_bound_no_figure_assumption": [ro(x) for x in extremes[0]],
        "O_vs_GI_bound_conditioned_on_GI_polygon_candidate": [ro(x) for x in extremes[1]],
        "IOTA_vs_GI_bound_conditioned_on_GI_polygon_candidate": [ro(a), ro(b)],
        "O_RADS_2_to_5_aggregate_witness_for_min_and_max": witnesses,
        "synthetic_permutation_control": True,
    }


def audit(raw):
    output = {"2024_T2": {}, "2023_positive_controls": {}, "2024_Fig4": figure(raw),
              "2024_paired_DeLong": exact_paired_envelope()}
    allsets = {}
    for name, (se, sp, ppv, npv) in PRINT24.items():
        s = candidates(se, sp, "rates")
        p = candidates(ppv, npv, "predictive_values")
        allsets[name] = (s, p)
        output["2024_T2"][name] = {
            "as_printed_Se_Sp_PPV_NPV_percent": list(PRINT24[name]),
            "by_Se_Sp": [matrix_dict(z) for z in s],
            "by_PPV_NPV": [matrix_dict(z) for z in p],
            "all_four_match": [matrix_dict(z) for z in sorted(set(s) & set(p))],
        }
    assert allsets["GI-RADS"] == ([(120, 13, 18, 126)], [(137, 40, 1, 99)])
    assert allsets["IOTA"] == ([(137, 17, 1, 122)], [(137, 17, 1, 122)])
    assert allsets["O-RADS"][0] == [(133, 13, 5, 126)]
    assert match(F(1, 2) * (F(137, POS) + F(122, NEG)), "0.935", 1)

    se0, se1 = F("0.8695"), F("0.8705")
    sp0, sp1 = F("0.9055"), F("0.9065")
    q0, q1 = F("0.77395"), F("0.77405")
    r0, r1 = F("0.98995"), F("0.99005")
    pi = [from_ppv(se1, sp1, q0), from_ppv(se0, sp0, q1)]
    ni = [from_npv(se0, sp0, r1), from_npv(se1, sp1, r0)]
    assert ni[1] < pi[0]
    output["2024_T2"]["lesion_matrix_count"] = (POS + 1) * (NEG + 1)
    output["2024_T2"]["GI_implied_positive_prevalence_decimal"] = {
        "from_printed_PPV_Se_Sp_bounds": [ro(x) for x in pi],
        "from_printed_NPV_Se_Sp_bounds": [ro(x) for x in ni],
        "from_reported_lesion_totals": ro(F(POS, POS + NEG)),
    }
    mg, mo = metrics(*allsets["GI-RADS"][0][0]), metrics(*allsets["O-RADS"][0][0])
    output["2024_T2"]["fixed_reported_Se_Sp_O_minus_GI_percentage_points"] = {
        k: ro((mo[k] - mg[k]) * 100) for k in ("PPV", "NPV")
    }
    output["2024_T2"]["O_RADS_abstract_predictive_value_candidate"] = [
        matrix_dict(z) for z in candidates("91.22", "96.18", "predictive_values")
    ]
    output["2024_T2"]["IOTA_binary_AUC"] = ro(F(1, 2) * (F(137, POS) + F(122, NEG)))
    output["2024_T2"]["normal_two_sided_P_from_printed_Z"] = {}
    for label, zs, printed in [("IOTA_vs_GI", "1.39", ".160"),
                                ("O_vs_IOTA", "5.09", ".003"),
                                ("O_vs_GI", "3.06", ".002")]:
        z = float(zs)
        p = erfc(z / sqrt(2))
        lo, hi = erfc((z + .005) / sqrt(2)), erfc((z - .005) / sqrt(2))
        output["2024_T2"]["normal_two_sided_P_from_printed_Z"][label] = {
            "printed_Z": zs, "printed_P": printed, "P": float(f"{p:.12g}"),
            "P_range_from_Z_rounding": [float(f"{x:.12g}") for x in (lo, hi)],
            "same_rounding": lo < float(printed) + .0005 and hi >= float(printed) - .0005,
        }

    u, a = auc_bins(CELLS23)
    assert u == 29417 and match(a, "0.947", 1)
    output["2023_positive_controls"]["ordinal_O_RADS_2_to_5_positive_negative"] = CELLS23
    output["2023_positive_controls"]["win_plus_half_ties"] = int(u)
    output["2023_positive_controls"]["pair_denominator"] = 88 * 353
    output["2023_positive_controls"]["AUC"] = ro(a)
    for key, th, chisq in [("T1_at_least_4", 2, "241.202"), ("T2_at_least_5", 3, "203.109")]:
        tp = sum(p for p, n in CELLS23[th:])
        fp = sum(n for p, n in CELLS23[th:])
        row = (tp, fp, 88 - tp, 353 - fp)
        chi = pearson(*row)
        assert match(chi, chisq, 1)
        output["2023_positive_controls"][key] = matrix_dict(row) | {"Pearson_chi_square": ro(chi)}
    output["2023_positive_controls"]["LR_positive_from_printed_one_decimal_rates"] = {
        "T1": ro(F("0.943")/(1-F("0.886"))),
        "T2": ro(F("0.579")/(1-F("0.986"))),
    }
    return output


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--figure", type=Path, help="use the exact public 2024 Figure 4 JPEG already downloaded")
    arg = ap.parse_args()
    if arg.figure:
        raw = arg.figure.read_bytes()
    else:
        with urlopen(Request(FIGURE_URL, headers={"User-Agent": "Mozilla/5.0"}), timeout=35) as f:
            raw = f.read()
    print(json.dumps(audit(raw), indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
