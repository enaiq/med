#!/usr/bin/env python3
"""Recompute published aggregate comparisons with Python stdlib only."""
import argparse
import json
import math
from decimal import Decimal
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
Z975 = NormalDist().inv_cdf(0.975)
def rounded(x, nd=9):
    return round(x, nd)

def bounds(x, decimals):
    u = 0.5 * 10 ** (-decimals)
    return (x - u, x + u)

def wald_cells(v):
    od = v.get("or_decimals", v.get("decimals"))
    cd = v.get("ci_decimals", v.get("decimals"))
    lo = bounds(v["low"], cd)
    hi = bounds(v["high"], cd)
    ob = bounds(v["or"], od)
    ctr = tuple(math.sqrt(a*b) for a,b in zip(lo,hi))
    c0 = math.sqrt(v["low"] * v["high"])
    se = math.log(v["high"] / v["low"]) / (2 * Z975)
    p_at_geo = math.erfc(abs(math.log(c0) / se) / math.sqrt(2))
    out = {"center_at_printed_CI": rounded(c0), "possible_log_Wald_or_from_CI_rounding": [rounded(x) for x in ctr],
           "printed_or_rounding_box": [rounded(x) for x in ob],
           "rounding_boxes_overlap": max(ctr[0],ob[0]) < min(ctr[1],ob[1]),
           "Wald_p_at_printed_CI_center": rounded(p_at_geo)}
    if "p" in v:
        se_by_p = abs(math.log(v["or"])) / NormalDist().inv_cdf(1-v["p"]/2)
        out["Wald_CI_if_printed_OR_and_p_exact"] = [rounded(v["or"] * math.exp(sign*Z975*se_by_p)) for sign in (-1,1)]
    return out

def audit(d):
    rehab = d["rehab_review_2000"]
    c5 = d["rehab_review_2005"]
    zz = d["zhejiang_2017"]
    ad = zz["ad_sampled_studies"]
    tb = zz["tbi_sampled_studies"]
    x = d["xiamen"]
    h = d["historical_population"]
    r = d["hospital_registries"]
    rehab_total = rehab["gray_subjects"] + rehab["niemann_subjects_in_review"]
    comp_perc = 100 * c5["class_1_comparisons_favouring_rehab"] / c5["class_1_comparisons_total"]
    blue = [round(tb[k], 2) for k in ("or","low","high")]
    tbi = wald_cells(x["tbi"])
    hyp = wald_cells(x["hypertension"])
    assert rehab_total == rehab["class_1_attention_subjects"]
    assert round(comp_perc,1) == c5["published_percent"]
    assert sum(zz["design_counts"].values()) == ad["n"] + tb["n"] == 23
    assert blue == zz["bluebook_values"]
    assert not tbi["rounding_boxes_overlap"]
    assert hyp["rounding_boxes_overlap"]
    assert hyp["Wald_p_at_printed_CI_center"] < x["hypertension"]["p_upper"]
    assert wald_cells(ad)["rounding_boxes_overlap"] and wald_cells(tb)["rounding_boxes_overlap"]
    per = h["per"]
    def den(n, rate):
        return Decimal(n) * per / Decimal(str(rate))
    implied_2019 = [int(den(n,rate)) for n,rate in zip(h["2019_cases"],h["2019_rates"])]
    assert implied_2019 == [1390000000, 1390000000]
    at_2025_scale = [round(rate * 1395000000 / per) for rate in h["2025_rates"]]
    assert [round(v/100) * 100 for v in at_2025_scale] == h["2025_cases"]
    assert [round(v/h["cases_rounding_to"]) * h["cases_rounding_to"] for v in h["2019_cases"]] == h["2026_cases"]
    all_pct = 100*r["gao_deaths_all"]/r["gao_analyzed_n"]
    severe_pct = 100*r["gao_deaths_severe"]/r["gao_severe_n"]
    other_pct = 100*(r["gao_deaths_all"]-r["gao_deaths_severe"])/(r["gao_analyzed_n"]-r["gao_severe_n"])
    assert (round(all_pct,1),round(severe_pct,1)) == (4.8,19.7)
    return {
      "rehab_2000_class_I_attention_reported_total": rehab_total,
      "rehab_2005_share_of_treatment_comparisons_percent": rounded(comp_perc),
      "zhejiang_bluebook_fingerprint": blue,
      "zhejiang_tbi_sampled_share_of_studies_percent": rounded(100*tb["n"]/(ad["n"]+tb["n"])),
      "zhejiang_ad_sampled_wald_control": wald_cells(ad),
      "zhejiang_tbi_sampled_wald_control": wald_cells(tb),
      "xiamen_survey_dementia_prevalence_percent": rounded(100*x["dementia"]/x["population_survey_n"]),
      "xiamen_cross_sectional_tbi_conditional_check": tbi,
      "xiamen_hypertension_wald_control": hyp,
      "historical_2019_implied_population_both_ends": implied_2019,
      "historical_2025_counts_if_reference_population_1395000000": at_2025_scale,
      "historical_2025_implied_population_at_printed_centers": [rounded(float(den(n,rate)), 3) for n,rate in zip(h["2025_cases"],h["2025_rates"])],
      "hospital_2020_all_short_term_mortality_percent": rounded(all_pct),
      "hospital_2020_severe_short_term_mortality_percent": rounded(severe_pct),
      "hospital_2020_nonsevere_short_term_mortality_percent": rounded(other_pct)
    }

if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    result = audit(json.loads((HERE/"inputs.json").read_text()))
    out = json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
    if args.check:
        assert out == (HERE/"results.json").read_text()
        print("Reproduction matches results.json")
    else:
        print(out,end="")
