#!/usr/bin/env python3
"""Offline arithmetic on published aggregate cells; standard library only."""
import itertools
import json
import math
from pathlib import Path

here = Path(__file__).resolve().parent
x = json.loads((here / "inputs.json").read_text(encoding="utf-8"))
liu, k = x["liu"], x["kaufer"]
ns = liu["groups"]
n = sum(ns)
assert n == liu["total"]
pad = liu["mean_sd_rounding_pad"]


def ssb(m):
    center = sum(a*b for a,b in zip(ns,m)) / n
    return sum(a*(b-center)**2 for a,b in zip(ns,m))


def f_tail_df1_two(f, d):
    return math.exp(-d/2 * math.log1p(2*f/d))


def pearson_r_p(r, sample):
    df = sample-2
    a = df / 2
    # I_(1-r*r)(df/2,1/2), t=v*v, composite Simpson quadrature
    b = math.sqrt(1-r*r)
    points = 4096
    h = b / points
    def v(t):
        return 2 * t**(2*a-1) / math.sqrt(1-t*t)
    s = v(0) + v(b) + sum((4 if i % 2 else 2)*v(i*h) for i in range(1,points))
    return s*h/3 / (math.gamma(a)*math.gamma(.5)/math.gamma(a+.5))


def rnd(v):
    return float(f"{v:.12g}")


continuous = {}
for row in liu["continuous"]:
    m, s, f = row["mean"], row["sd"], row["f"]
    assert min(s) > pad
    max_between = max(ssb([a+b*pad for a,b in zip(m,sign)])
                      for sign in itertools.product([-1,1], repeat=len(ns)))
    lower_var = (min(s)-pad)**2
    upper = max_between/(2*lower_var)
    mse = sum((a-1)*b*b for a,b in zip(ns,s))/(n-len(ns))
    full = ssb(m)/(2*mse)
    min_f = f - liu["f_display_pad"]
    q = {"published_f":f, "published_p":row["p_print"],
         "full_n_nominal_ordinary_f":rnd(full), "relaxed_ordinary_f_upper":rnd(upper),
         "published_f_lower_minus_upper":rnd(min_f-upper)}
    assert upper < min_f
    if row["key"] == "middle_temporal":
        diameter = max(m)-min(m)+2*pad
        min_effective_n = 8*min_f*lower_var/diameter**2
        df2 = math.ceil(min_effective_n)-3
        q.update({"effective_n_continuous_lower_if_reported_f":rnd(min_effective_n),
                  "residual_df_lower_if_reported_f":df2,
                  "standard_f_p_upper_if_reported_f":rnd(f_tail_df1_two(min_f,df2))})
        assert q["standard_f_p_upper_if_reported_f"] < .045
    continuous[row["key"]] = q

categorical = {}
for row in liu["categorical"]:
    h = sum(row["yes"])/n
    chi = sum((a-b*h)**2/(b*h*(1-h)) for a,b in zip(row["yes"],ns))
    delta = abs(chi-row["chi2"])
    categorical[row["key"]] = {"published_chi2":row["chi2"],"published_p":row["p_print"],
        "yes_total":sum(row["yes"]), "pearson_chi2":rnd(chi),
        "pearson_p":rnd(math.exp(-chi/2)), "p_from_printed_chi2_df2":rnd(math.exp(-row["chi2"]/2)),
        "pearson_matches_printed_chi2":delta <= .0005}
assert sum(o["pearson_matches_printed_chi2"] for o in categorical.values()) == 8
assert not categorical["stroke"]["pearson_matches_printed_chi2"]

retest = {}
for mode in ("severity","distress"):
    r = k["retest_r_"+mode]
    p_lo = pearson_r_p(r+k["r_pad"],k["retest_n"])
    p_hi = pearson_r_p(r-k["r_pad"],k["retest_n"])
    retest[mode] = {"r_reported":r,"two_sided_p_at_reported_r":rnd(pearson_r_p(r,k["retest_n"])),
      "two_sided_p_range":[rnd(p_lo),rnd(p_hi)],
      "one_sided_p_min_matching_direction":rnd(p_lo/2),
      "published_p_upper":k["printed_p_upper"]}
assert retest["severity"]["one_sided_p_min_matching_direction"] > k["printed_p_upper"]
assert retest["distress"]["two_sided_p_range"][1] < k["printed_p_upper"]

tbl = k["table4"]
d = len(k["domain_names"])
slots = d*k["participants"]
freq = {}
for mode in ("any","moderate_severe"):
    full, short = tbl["npi_"+mode], tbl["npi_q_"+mode]
    assert len(full) == len(short) == d
    fa, sa = sum(full),sum(short)
    freq[mode] = {"npi_sum":fa,"npi_q_sum":sa,"comparison_slots":slots,
                  "net_percentage_points_q_minus_full":rnd(100*(sa-fa)/slots),
                  "mean_absolute_percentage_points":rnd(100*sum(abs(a-b) for a,b in zip(full,short))/slots)}
assert freq["any"]["npi_sum"] == 261 and freq["any"]["npi_q_sum"] == k["results_npi_q_any"]
assert [freq["moderate_severe"][c] for c in ("npi_sum","npi_q_sum")] == [144,142]
freq["from_results_printed_counts"] = {"npi_results_count":k["results_npi_any"], 
   "net_percentage_points_q_minus_full":rnd(100*(k["results_npi_q_any"]-k["results_npi_any"])/slots)}
ranges = {s.removesuffix("_per_domain_max")+"_total_max":d*p for s,p in k["score_ranges"].items()}
assert ranges == {"npi_full_total_max":144,"npi_q_severity_total_max":36,"npi_q_distress_total_max":60}

output = {"liu":{"ordinary_anova":continuous,"pearson_categorical":categorical,
    "trajectory_group_percentages":[rnd(100*a/n) for a in ns]},
    "kaufer":{"retest_correlations":retest,"table4_domain_count_reconstruction":freq,
              "scale_maxima_for_12_domains":ranges,"table1_minima":k["table1_observed_symptom_score_min"]}}
print(json.dumps(output,ensure_ascii=False,indent=2,sort_keys=True))
