#!/usr/bin/env python3
"""Recompute published aggregate constraints; standard library, no inputs."""
from fractions import Fraction as F
from math import log
import json


def compatible(k, n, value, dp):
    printed = F(value)
    half = F(1, 2 * 10**dp)
    return printed - half <= F(100 * k, n) < printed + half


def percent(k, n, dp):
    q = F(100 * k * 10**dp, n) + F(1, 2)
    scaled = q.numerator // q.denominator
    return f"{scaled // 10**dp}.{scaled % 10**dp:0{dp}d}"


def denominators(k, value, dp, maximum):
    return [n for n in range(max(k, 1), maximum + 1)
            if compatible(k, n, value, dp)]


def rows(data, n, dp):
    return [{"field": name, "printed_numerator": k, "printed_percent": p,
             "percent_at_header_denominator": percent(k, n, dp),
             "bounded_denominators": denominators(k, p, dp, n)}
            for name, k, p in data]


def point(hr, diameter_hr):
    return 100 * log(hr) / (22 * log(diameter_hr))


def bordered_points(hr, diameter_hr):
    return {"central": round(point(hr, diameter_hr), 6),
            "outer_lower": round(point(hr - .0005, diameter_hr + .0005), 6),
            "outer_upper": round(point(hr + .0005, diameter_hr - .0005), 6)}


li = rows([("A", 15, "52.7"), ("B", 3, "31.0"), ("C", 1, "3.4"),
           ("cirrhosis", 9, "13.8")], 29, 1)
match_numerators = {p: [k for k in range(30) if compatible(k, 29, p, 1)]
                    for p in ("52.7", "31.0", "3.4", "13.8")}
li_controls = rows([("AFP", 12, "41.4"), ("CA19-9", 8, "27.6"),
                    ("CA125", 3, "10.3"), ("CEA", 2, "6.9"),
                    ("vascular_invasion", 7, "24.1"),
                    ("satellite_lesions", 6, "20.7"),
                    ("extrahepatic_lesions", 11, "37.9")], 29, 1)
epi = [(17, "58.6"), (5, "17.2"), (1, "3.4"), (7, "24.1")]
mes = [(10, "34.5"), (1, "3.4"), (3, "10.3"), (2, "6.9"),
       (2, "6.9"), (3, "10.3"), (6, "20.7"), (2, "6.9")]

zhao = rows([("CT", 70, "88.61"), ("ultrasound", 27, "34.18"),
             ("MRI", 18, "22.78"), ("necrosis", 76, "82.61"),
             ("capsule", 16, "17.58"), ("resection", 87, "93.55"),
             ("cirrhosis", 48, "51.61"), ("men", 69, "74.19"),
             ("women", 24, "25.81")], 93, 2)
points = {"cirrhosis": bordered_points(2.096, 1.101),
          "no_intact_capsule": bordered_points(3.746, 1.101)}
for key, printed in [("cirrhosis", 35), ("no_intact_capsule", 62.5)]:
    v = points[key]
    v["printed_points"] = printed
    assert v["outer_lower"] < printed < v["outer_upper"]

assert [v["bounded_denominators"] for v in li] == [[], [], [29], []]
assert list(match_numerators.values()) == [[], [9], [1], [4]]
assert all(v["percent_at_header_denominator"] == v["printed_percent"]
           for v in li_controls)
assert all(compatible(k, 29, val, 1) for k, val in epi + mes)
assert sum(k for k, _ in epi) == 30 and sum(k for k, _ in mes) == 29
assert [v["bounded_denominators"] for v in zhao] == (
    [[79]] * 3 + [[92], [91]] + [[93]] * 4)

out = {
    "li_discussion": {
        "header_denominator": 29,
        "same_sentence": li,
        "adjacent_controls": li_controls,
        "matching_numerators_at_header_n": match_numerators,
        "epithelial_sum": sum(k for k, _ in epi),
        "mesenchymal_sum": sum(k for k, _ in mes),
        "both_partitions_cells_reproduce": True,
        "local_epithelial_control_sum": 3 + 1 + 2
    },
    "publication_counts": {
        "cmu_reported_total": 17 + 10,
        "earlier_cited_yamamoto_review": 36,
        "difference_in_published_sizes": 36 - (17 + 10),
        "li_discussion_total_including_local": 29,
        "li_local": 6,
        "li_literature_articles": 17,
        "li_literature_cases": 23,
        "sun_yat_sen_separate_labels": {"SC": 10, "CS": 14, "sum": 10 + 14}
    },
    "zhao": {
        "header_denominator": 93, "resection_n": 87, "model_n": 68,
        "model_capsule_yes_n": 12,
        "model_capsule_yes_percent": percent(12, 68, 2),
        "rows": zhao,
        "ct_ultrasound_intersection_min_if_common_79": max(0, 70 + 27 - 79),
        "nomogram_points_rounding_outer_envelopes": points
    }
}
print(json.dumps(out, indent=2, sort_keys=True))
