"""R190: calculations from published group aggregates only. Offline Python 3."""
from decimal import Decimal as D, ROUND_HALF_UP
from math import comb
from pathlib import Path
import json

data = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

def pct(a, n):
    return D(100) * a / n

def rounded(a, n, places):
    return pct(a, n).quantize(D(10) ** (-places), rounding=ROUND_HALF_UP)

def unique_count(displayed, n, places=1):
    display = D(str(displayed))
    candidates = [a for a in range(n + 1) if rounded(a, n, places) == display]
    assert len(candidates) == 1, (display, n, candidates)
    return candidates[0]

def pairs_percent(counts, denominators, digits=4):
    return [str(rounded(a, n, digits)) for a, n in zip(counts, denominators)]

def fisher_two_sided(a, n, b, m):
    events = a + b
    weights = {x: comb(n, x) * comb(m, events - x)
               for x in range(max(0, events - m), min(n, events) + 1)}
    return D(sum(w for w in weights.values() if w <= weights[a])) / sum(weights.values())

cyto = data["cyto_pv"]
size = cyto["randomized"]
ends = cyto["endpoints"]
assert sum(size) == 365
for source in ends.values():
    if "reported_pct" in source:
        assert pairs_percent(source["count"], size, 1) == [str(x) for x in source["reported_pct"]]
primary = ends["primary"]["count"]
expanded = ends["expanded"]["count"]
cv_deaths = ends["cv_death"]["count"]
all_deaths = ends["all_death"]["count"]
assert all(p > d for p, d in zip(primary, all_deaths))

eclap = data["eclap"]
eclap_randomized = sum(eclap["randomized"])
assert eclap_randomized + eclap["observational"] == eclap["project_total"]
assert eclap["reported_cn_randomized"] - eclap_randomized == 14

response = data["response"]
n = response["randomized"]
assert sum(n) == 222
new = {}
for name in ("primary", "week80"):
    vals = response[name]
    hct = [unique_count(p, d) for p, d in zip(vals["hematocrit_pct"], n)]
    spleen = [unique_count(p, d) for p, d in zip(vals["spleen_pct"], n)]
    both = vals["composite"]
    either = [x + y - z for x, y, z in zip(hct, spleen, both)]
    assert all(0 <= z <= min(x, y) for z, x, y in zip(both, hct, spleen))
    new[name] = {"hct_counts_at_displayed_precision": hct,
                 "spleen_counts_at_displayed_precision": spleen,
                 "both_counts": both, "either_counts": either,
                 "either_pct": pairs_percent(either, n),
                 "composite_pct": pairs_percent(both, n),
                 "chr_fisher_two_sided": str(fisher_two_sided(
                     vals["complete_heme"][0], n[0], vals["complete_heme"][1], n[1]).quantize(D("0.0000001")))}
    if name == "primary":
        assert rounded(either[0], n[0], 1) == D(str(vals["one_or_more_component_experimental_pct"]))
        for endpoint, counts in (("hematocrit", hct), ("spleen", spleen),
                                 ("complete_heme", vals["complete_heme"])):
            assert pairs_percent(counts, n, 0) == [str(x) for x in response["china_both_guidelines"][endpoint]]

assert new["primary"]["both_counts"] == response["label_2014"]["primary_composite"]
assert new["week80"]["both_counts"] == response["label_2022"]["primary_composite"]
assert D(new["primary"]["chr_fisher_two_sided"]).quantize(D("0.0001")) == D(str(response["label_2014"]["complete_heme_p"]))
assert new["primary"]["either_counts"] == [85, 22]
assert new["week80"]["either_counts"] == [85, 21]

symptom = response["symptom_evaluable"]
symptom_a, symptom_n = symptom["count"], symptom["denominator"]
assert pairs_percent(symptom_a, symptom_n, 0) == [str(x) for x in symptom["printed"]]

out = {
    "CYTO_PV": {
        "pct": {k: pairs_percent(v["count"], size) for k, v in ends.items()},
        "primary_members_outside_cv_death_at_least": [a - b for a, b in zip(primary, cv_deaths)],
        "primary_members_outside_all_death_at_least": [a - b for a, b in zip(primary, all_deaths)],
        "added_by_expanded_composite": [a - b for a, b in zip(expanded, primary)]
    },
    "ECLAP": {
        "randomized_arms_sum": eclap_randomized,
        "observational_plus_randomized": eclap["observational"] + eclap_randomized,
        "difference_chinese_text_minus_original": eclap["reported_cn_randomized"] - eclap_randomized
    },
    "RESPONSE": {**new,
                 "symptom_evaluable_pct": pairs_percent(symptom_a, symptom_n),
                 "counterfactual_same_numerator_randomized_pct": pairs_percent(symptom_a, n)}
}
print(json.dumps(out, ensure_ascii=False, indent=2))
