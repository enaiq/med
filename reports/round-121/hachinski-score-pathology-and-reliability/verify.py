#!/usr/bin/env python3
"""Recompute published Hachinski aggregates; public group summaries only."""
import json
import math
from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path

p = Path(__file__).resolve().parent
d = json.loads((p / "inputs.json").read_text(encoding="utf-8"))

def rounded_band(x):
    a = Decimal(x)
    h = Decimal(5).scaleb(a.as_tuple().exponent - 1)
    return F(a-h), F(a+h)

def intersects(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])

def fmt(x):
    return round(float(x), 12)

def pt_count_band(printed, denominator):
    lo, hi = rounded_band(printed)
    return [k for k in range(denominator+1) if lo <= F(100*k, denominator) <= hi]

def sum_band(printed_mean, n, range_=(0, 18)):
    a, b = rounded_band(printed_mean)
    return max(math.ceil(a*n), range_[0]*n), min(math.floor(b*n), range_[1]*n)

def combine_sd(groups, means, sds):
    n = sum(x[1] for x in groups)
    weighted_mean = sum(v[1]*m for v, m in zip(groups, means))/n
    ss = sum((v[1]-1)*s*s + v[1]*(m-weighted_mean)**2
             for v, m, s in zip(groups, means, sds))
    return math.sqrt(ss/(n-1))

m = d["moroney1997"]
g = m["groups"]
n = m["total_n"]
c = sum(x[1] for x in g)
assert n == c
mean_centres = [F(x[2]) for x in g]
sd_centres = [F(x[3]) for x in g]
mean_bands = [rounded_band(x[2]) for x in g]
sd_bands = [rounded_band(x[3]) for x in g]
pmean = sum(F(x[2])*x[1] for x in g)/n
mbounds = [sum(x[1]*v[i] for x, v in zip(g, mean_bands))/n for i in (0, 1)]
gbounds = rounded_band(m["total_mean"])
assert mbounds[0] > gbounds[1]
# Across the whole band AD is the only group below the weighted mean. The derivative
# of the between-group sum of squares w.r.t. a group mean is 2*n_i*(mean_i-pool).
assert mean_bands[0][1] < mbounds[0]
assert all(b[0] > mbounds[1] for b in mean_bands[1:])
sd_low = combine_sd(g, [mean_bands[0][1], mean_bands[1][0], mean_bands[2][0]], [x[0] for x in sd_bands])
sd_high = combine_sd(g, [mean_bands[0][0], mean_bands[1][1], mean_bands[2][1]], [x[1] for x in sd_bands])
sbounds = [sum_band(x[2], x[1]) for x in g]
zs = sum_band(m["total_mean"], n)
sums = [sum(x[i] for x in sbounds) for i in (0, 1)]

first_loss = []
for total_lost in range(0, 31):
    for ad_lost in range(total_lost+1):
        for mid_lost in range(total_lost-ad_lost+1):
            lost = [ad_lost, mid_lost, total_lost-ad_lost-mid_lost]
            effective = [v[1]-l for v, l in zip(g, lost)]
            if min(effective) <= 0:
                continue
            subgroup = [sum_band(v[2], q) for v, q in zip(g, effective)]
            combined = [sum(x[j] for x in subgroup) for j in (0, 1)]
            printed = sum_band(m["total_mean"], sum(effective))
            if intersects(combined, printed):
                first_loss.append(True)
    if first_loss:
        break

v = d["chui2000"]
nv, nr = v["vignettes"], v["centers"]
n_ratings, n_pairs = nv*nr, nv*math.comb(nr, 2)
rows = []
for name, rate, agreement, k in v["table3_rows"]:
    pos = pt_count_band(rate, n_ratings)
    match = pt_count_band(agreement, n_pairs)
    assert len(pos) == len(match) == 1
    positive = F(pos[0], n_ratings)
    observed = F(match[0], n_pairs)
    chance_fleiss = positive*positive+(1-positive)*(1-positive)
    kappa = (observed-chance_fleiss)/(1-chance_fleiss)
    kmt = rounded_band(k)
    rows.append({"criterion":name,"positive_ratings":pos[0],"agreeing_pairs":match[0],
                 "kappa_fleiss":fmt(kappa),"fleiss_matches_table3_rounding":kmt[0]<=kappa<=kmt[1],
                 "chance_agreement_fleiss":fmt(chance_fleiss)})

orig, mod = rows[1], rows[2]
assert orig["fleiss_matches_table3_rounding"] and mod["fleiss_matches_table3_rounding"]
roca = {label:{m["reported_roc_sensitivity_percent"]:pt_count_band(m["reported_roc_sensitivity_percent"], n1),
               m["reported_roc_specificity_percent"]:pt_count_band(m["reported_roc_specificity_percent"], n1)}
        for label,n1 in [(g[0][0],g[0][1]),(g[1][0],g[1][1])]}
assets=d["li2023"]["web_tables"]
control, cognit, comparator=[x["assets"] for x in assets["assets_on_current_publisher_domain"]]
matrix=[[x==y for y in control] for x in cognit]
diag = sum(matrix[i][i] for i in range(len(cognit)))
off = sum(matrix[i][j] for i in range(len(cognit)) for j in range(len(control)) if i != j)
negative = sum(x==y for x in cognit for y in comparator)
g2 = assets["visual_table2_identification"]["GOLD_grade_2"]
den = assets["visual_table2_identification"]["group_N"]
result = {
 "journal_web_asset_comparison":{
       "same_sequence_equal_recorded_bytes_and_sha256":diag,
       "off_diagonal_matches":off,
       "off_diagonal_comparisons":len(cognit)*len(control)-len(cognit),
       "negative_control_matches":negative,
       "negative_control_comparisons":len(cognit)*len(comparator),
       "comparison_matrix_cognitive_vs_copd":matrix,
       "GOLD_grade_2_percent_from_actual_image":[fmt(F(100*x,n)) for x,n in zip(g2,den)],
       "old_domain_status":assets["published_legacy_http_code"],
       "current_publisher_domain_status":assets["observed_current_domain_jpeg_http_code"]
    },
 "neurology_1997":{
      "n3_sum":n,
      "pooled_mean_from_printed_group_centers":fmt(pmean),
      "group_rounding_implied_mean_band":list(map(fmt,mbounds)),
      "published_overall_mean_band":list(map(fmt,gbounds)),
      "integer_sum_band_from_groups":sums,
      "integer_sum_band_from_overall":zs,
      "smallest_deficit_under_integer_same_subset_mean_model":total_lost,
      "count_of_compatible_aggregate_loss_splits_at_minimum":len(first_loss),
        "pooled_sample_sd_centers":fmt(combine_sd(g,mean_centres,sd_centres)),
      "pooled_sample_sd_continuous_band":[fmt(sd_low),fmt(sd_high)],
      "published_overall_sd_band":list(map(fmt,rounded_band(m["total_sd"]))),
      "pooled_sd_bands_overlap":intersects([sd_low,sd_high],list(map(float,rounded_band(m["total_sd"])))),
      "roc_integer_candidates_if_full_single_unweighted_fixed_cutoff":roca,
      "warning_roc_counts":"Single empirical cutoff and denominators are conditional; this does not rerun the ROC or settle its weighting."},
 "arch_neurol_2000":{
      "ratings":n_ratings,"within_vignette_possible_pairs":n_pairs,
      "table3_rows":rows,
      "original_abstract_kappa_upper_rounding_boundary":fmt(rounded_band(v["abstract_original_kappa"])[1]),
      "modified_results_kappa_upper_rounding_boundary":fmt(rounded_band(v["results_modified_kappa"])[1]),
      "chance_model_pairwise_bound":"If center margins are counted with equally available pairs, P_e from averaging center pairs <= pooled-margin P_e, so kappa >= pooled (Fleiss-style) kappa."
 },
 "domestic_2023":{
      "printed_HIS_range":d["li2023"]["HIS_range"],"printed_mixed_score_band":d["li2023"]["HIS_mixed_threshold_band"],
      "reference_reached":d["li2023"]["reached_reference_doi"],"reference_scope":d["li2023"]["reference_target"]
 }
}
print(json.dumps(result,indent=2,sort_keys=True,ensure_ascii=False))
