#!/usr/bin/env python3
"""Recompute published AUC intervals and cohort arithmetic from aggregate text."""
import json
from fractions import Fraction as F

RAW = (
    ("training", "XGBoost", 792, 755, 830),
    ("training", "random_forest", 792, 754, 831),
    ("training", "SVM", 757, 717, 797),
    ("training", "KNN", 727, 685, 768),
    ("validation", "XGBoost", 758, 696, 820),
    ("validation", "random_forest", 750, 688, 811),
    ("validation", "SVM", 707, 640, 772),
    ("validation", "KNN", 717, 652, 873),
)
HALF = F(1, 2000)
rows = []
for split, name, p, lo, hi in RAW:
    point, lower, upper = (F(x, 1000) for x in (p, lo, hi))
    center = (lower+upper)/2
    entry = {"split": split, "model": name, "point": float(point),
             "lower": float(lower), "upper": float(upper),
             "point_to_lower": float(point-lower),
             "upper_to_point": float(upper-point),
             "interval_midpoint": float(center),
             "absolute_point_midpoint_distance": float(abs(center-point)),
             "minimum_absolute_midpoint_gap_with_rounding": float(max(0, abs(center-point)-2*HALF)),
             "minimum_absolute_two_side_distance_gap_with_rounding": float(max(0, abs(upper+lower-2*point)-4*HALF))}
    assert lower <= point <= upper
    rows.append(entry)

target = rows[-1]
assert target["point_to_lower"] == .065 and target["upper_to_point"] == .156
assert target["minimum_absolute_midpoint_gap_with_rounding"] == .0445
assert target["minimum_absolute_two_side_distance_gap_with_rounding"] == .089
assert max(x["absolute_point_midpoint_distance"] for x in rows[:-1]) == .001
best = {
    split: [x["model"] for x in rows if x["split"] == split and x["point"] == max(
        y["point"] for y in rows if y["split"] == split)]
    for split in ("training", "validation")
}
assert best == {"training": ["XGBoost", "random_forest"], "validation": ["XGBoost"]}
assert 584+249 == 833 and 2322-833 == 1489
result = {
    "constituency_labels_for_48_9_percent": [
        {"source": "Huang and Lin 2025, Discussion [16]", "disease_label": "rectal SCC", "percent": 48.9},
        {"source": "Astaras et al. 2021, Outcomes [4]", "disease_label": "rectal SCC", "percent": 48.9},
        {"source": "Shi et al. 2018, Discussion [7]", "disease_label": "colorectal SCC", "percent": 48.9,
         "diagnostic_window_reported_by_this_citation": [1991, 2000]},
    ],
    "published_wuhan_study": {"lower_age_years": 20, "screened": 2322, "analyzed": 833,
                              "training": 584, "validation": 249,
                              "training_percent": round(100*584/833, 9),
                              "validation_percent": round(100*249/833, 9),
                              "own_published_five_year_survival_percent": 63.01,
                              "published_topography_token": "C20.9",
                              "same_sentence_morphology_tokens": ["8052", "8070-8076", "8083", "8084"]},
    "auc_rows": rows,
    "maximum_point_display_by_split": best,
}
print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False))
