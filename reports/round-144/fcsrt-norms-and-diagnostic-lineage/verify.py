"""Recompute only published aggregate values. Python 3 standard library."""

import itertools
import json
import math
from fractions import Fraction as Q
from pathlib import Path


def student_two(t, df):
    # Symmetric Student density. theta=atan(t/sqrt(df)); integrate via Simpson.
    k = 8192
    width = math.atan(abs(t) / math.sqrt(df)) / k
    y = lambda j: math.cos(j * width)**(df - 1)
    to_t = width * (y(0) + y(k) + 4 * sum(y(j) for j in range(1, k, 2))
                    + 2 * sum(y(j) for j in range(2, k, 2))) / 3
    factor = math.exp(math.lgamma((df + 1) / 2) - math.lgamma(df / 2)) / math.sqrt(math.pi)
    return 1 - 2 * factor * to_t


def tests(n, delta, s):
    a, b = n
    va, vb = s[0]**2, s[1]**2
    pooled = ((a - 1) * va + (b - 1) * vb) / (a + b - 2)
    v1, v2 = va / a, vb / b
    df = (v1 + v2)**2 / (v1**2 / (a - 1) + v2**2 / (b - 1))
    return {"pooled": (delta / math.sqrt(pooled * (1/a + 1/b)), a + b - 2),
            "welch": (delta / math.sqrt(v1 + v2), df)}


def r9(x):
    return round(x, 9)


def t_record(n, row):
    delta = row["mean"][0] - row["mean"][1]
    center = tests(n, delta, row["sd"])
    tmin = tests(n, delta - .01, [s + .005 for s in row["sd"]])
    tmax = tests(n, delta + .01, [s - .005 for s in row["sd"]])
    pct = 0.5 * 10 ** (-row["p_precision"])
    out = {"name": row["name"], "printed_t": row["reported_t"],
           "printed_p": row["reported_p"], "models": {},
           "printed_t_p_any_df_bounding_interval": []}
    for name, (val, df) in center.items():
        lo, hi = tmin[name][0], tmax[name][0]
        out["models"][name] = {"t": r9(val), "df": r9(df), "two_sided_p": r9(student_two(val, df)),
                               "p_using_printed_t": r9(student_two(row["reported_t"], df)),
                               "summary_t_range": [r9(lo), r9(hi)],
                               "summary_range_contains_printed_t": lo <= row["reported_t"] <= hi}
    # Ordinary pooled df=N-2; Welch df between min(n_i)-1 and N-2.
    # Tail decreases with increasing |t| or df. Include t rounding.
    p_low = student_two(row["reported_t"] + .0005, sum(n)-2)
    p_high = student_two(row["reported_t"] - .0005, min(n)-1)
    out["printed_t_p_any_df_bounding_interval"] = [r9(p_low), r9(p_high)]
    assert p_high < row["reported_p"] - pct
    assert all(model["summary_range_contains_printed_t"] for model in out["models"].values())
    return out


def z_record(row):
    z = abs(row["z"])
    p = math.erfc(z / math.sqrt(2))
    # Favorable tail from largest |Z| permitted by the published third decimal.
    minimum = math.erfc((z + .0005) / math.sqrt(2)) / 2
    return {"measure": row["name"], "printed_z": row["z"],
            "printed_p": [row["op"], row["reported_p"]], "normal_two_sided_p": r9(p),
            "normal_one_sided_p": r9(p / 2), "minimum_one_sided_allowing_z_rounding": r9(minimum),
            "compatible": p < row["reported_p"] if row["op"] == "<" else minimum <= row["reported_p"] + .0005}


def moments_ok(spec, S, SS):
    n = spec["n"]
    half = Q(1, 200)
    m, sd = Q(spec["mean"]), Q(spec["sd"])
    variance = (SS-Q(S*S,n))/(n-1)
    return abs(Q(S,n)-m) <= half and max(Q(0), sd-half)**2 <= variance <= (sd+half)**2


def moment_triples(spec):
    n = spec["n"]
    for a in range(n+1):
        for b in range(n-a+1):
            c = n-a-b
            if spec["min"] != (14 if a else 15 if b else 16) or c == 0:
                continue
            if moments_ok(spec,14*a+15*b+16*c,196*a+225*b+256*c):
                yield a,b,c


def ceiling_check(d):
    n = sum(d["n"])
    out = {}
    for name, pct in d["ceiling_percent"].items():
        p = Q(str(pct))
        out[name] = [k for k in range(n+1) if abs(Q(100*k,n)-p) <= Q(1,20)]
    by_education = [list(moment_triples(spec)) for spec in d["dtr_education"]]
    compatible_max = set()
    for fit in itertools.product(*by_education):
        a,b,c = map(sum,zip(*fit))
        if moments_ok(d["dtr_total"],14*a+15*b+16*c,196*a+225*b+256*c):
            compatible_max.add(c)
    assert out["DTR"] == sorted(compatible_max) == [355]
    return {"n": n, "counts_consistent_with_whole_sample_ceiling": out,
            "dtr_ceiling_counts_from_table_2_education_and_total_moments": sorted(compatible_max)}


def corr_p(r, n):
    return r9(student_two(r * math.sqrt((n-2)/(1-r*r)), n-2))


def ruijin_check(r):
    table = [dict(x, ordinary_t_approx_p=corr_p(x["r"],r["n"])) for x in r["table"]]
    for x in table:
        assert round(x["ordinary_t_approx_p"],3) == x["p"]
    assert round(corr_p(r["summary_r"],r["n"]),3) == r["summary_p"]
    return {"n":r["n"],"summary_r":r["summary_r"],"summary_p":r["summary_p"],
            "summary_r_p_ordinary_t_approx":corr_p(r["summary_r"],r["n"]),"table":table,
            "r_delta":r9(r["summary_r"]-r["table"][2]["r"])}


def diagnostic_check(d):
    ad_intact = d["case_intact"]
    b_intact = d["comparison_intact"]
    ad_imp = d["case_n"] - ad_intact
    b_imp = d["comparison_n"] - b_intact
    orr = (ad_imp*b_intact)/(ad_intact*b_imp)
    beta = math.log(orr)
    se2 = sum(1/x for x in [ad_intact,b_intact,ad_imp,b_imp])
    correct = b_intact + ad_imp
    accuracy = correct / (d["case_n"] + d["comparison_n"])
    pct_se_model = 100*b_intact/(b_intact + ad_intact)
    pct_sp_model = 100*ad_imp/(b_imp + ad_imp)
    assert round(pct_se_model,1)==d["paper_sensitivity_pct"]
    assert round(pct_sp_model,1)==d["paper_specificity_pct"]
    assert round(100*accuracy,1)==d["paper_accuracy_pct"] and orr==d["paper_odds_ratio"]
    return {"clinical_reference_ad": {"sensitivity_pct":r9(100*ad_imp/d["case_n"]),
                                      "specificity_pct":r9(100*b_intact/d["comparison_n"])},
            "model_target_intact_fcsrt": {"sensitivity_pct":r9(pct_se_model),
                                         "specificity_pct":r9(pct_sp_model)},
            "correct_predictions":correct,"n":d["case_n"]+d["comparison_n"],
            "accuracy_pct":r9(100*accuracy),"odds_ratio_ad_for_impaired":orr,
            "log_odds_ad_for_impaired":r9(beta),"wald_chi_square":r9(beta*beta/se2)}


def main():
    d = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8"))
    t = d["taiwan"]
    c = d["citation"]
    out = {"taiwan": {"demographic": [t_record(t["n"], row) for row in t["demographic"]],
                       "recall":[z_record(row) for row in t["recall"]]},
           "ruijin":ruijin_check(d["ruijin"]),
           "diagnostic":diagnostic_check(d["diagnostic"]),
           "citation":{"domestic_identical_se_sp_pair_pct":c["guideline_2018"],
                       "baseline_group_totals":sum(c["upstream_validation_n"]),
                       "prospective_aMCI_n":c["longitudinal_amci_n"]}}
    assert [x["compatible"] for x in out["taiwan"]["recall"]] == [True,False]
    assert c["guideline_2018"]==c["consensus_2022"]==c["consensus_2024"]==c["consensus_2025"]
    out["taiwan"]["ceiling_control"] = ceiling_check(t)
    k=sum(t["table3_itr_sex_trials_thousandths"])
    assert k==t["table3_itr_sex_total_thousandths"]==-73
    out["taiwan"]["table3_control"]={"sum_trials_thousandths":k,"reported_total_thousandths":-73}
    print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
