"""Recompute R254 using only the recorded publication aggregates."""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP
import json

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
h, c, k = d["hou"], d["chen"], d["kaig_translation"]

def pct(n, den):
    return Decimal(n) * Decimal(100) / Decimal(den)

def one(value):
    return str(value.quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

n = c["lesions"]
hgd = c["high_grade_including_cancer"]
cancer = c["associated_adenocarcinoma"]
assert hgd >= cancer
assert one(pct(hgd, n)) == c["author_hgd_percent"] == h["introduction_adenocarcinoma_range"][1]
assert one(pct(cancer, n)) == c["author_associated_adenocarcinoma_percent"]

def candidates(desired, denominator):
    return [x for x in range(denominator + 1) if one(pct(x, denominator)) == desired]

full_denominator_matches = {label: {"denominator": den, "counts": candidates("51.2", den)}
                            for label, den in d["other_reported_integer_denominators"].items()}
assert all(not x["counts"] for x in full_denominator_matches.values())
assert sum(h["grade_count"].values()) == sum(h["site_lesions"].values()) == h["lesions"]
assert sum(h["gastric_sublocations"]) == h["site_lesions"]["stomach"]
local_high_count = h["grade_count"]["both_lgd_and_hgd"] + h["grade_count"]["hgd_only"]
assert one(pct(local_high_count, h["lesions"])) == h["abstract_hgd_percent"]
assert h["introduction_adenocarcinoma_range"] == k["adenocarcinoma_range"]
assert h["range_reference_numbers"] == k["range_reference_numbers"]
assert c["reference_number"] not in h["range_reference_numbers"]

print(json.dumps({
    "Chen_2009_high_grade_including_cancer": {"count": hgd, "denominator": n,
        "percent": one(pct(hgd, n))},
    "Chen_2009_associated_adenocarcinoma": {"count": cancer, "denominator": n,
        "percent": one(pct(cancer, n))},
    "Chen_difference_percentage_points_exact_to_6_places":
        str(pct(hgd-cancer, n).quantize(Decimal("0.000001"))),
    "Chen_high_grade_excluding_associated_adenocarcinoma_count": hgd-cancer,
    "Chen_ratio_of_the_two_grade_counts": str(Decimal(hgd) / Decimal(cancer)),
    "fixed_reported_full_denominator_candidates_for_51_2": full_denominator_matches,
    "Hou_local_all_sites_HGD": {"count": local_high_count, "denominator": h["lesions"],
        "percent": one(pct(local_high_count, h["lesions"]))},
    "Hou_gastric_site_count": h["site_lesions"]["stomach"],
    "KAIG_exact_range_and_reference_group_match": True,
    "WHO_gastric_chapter_adenoma_labels_additional_to_Hou_pair":
        sorted(set(d["iarc_chapter_adenoma_labels"]) - set(h["classification_labels"])),
}, indent=2, ensure_ascii=False))
