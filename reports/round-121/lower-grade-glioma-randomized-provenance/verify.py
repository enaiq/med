#!/usr/bin/env python3
"""Offline reproducibility for publicly reported group aggregates."""
import itertools
import json
from fractions import Fraction as F
from pathlib import Path

d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
e, r, t = [d[k] for k in ("e3f05", "rtog9802", "eortc22033")]
triples = list(itertools.product([0, 1], repeat=3))
source = [x for x in triples if any(x)]
local1 = [x for x in triples if (x[0] and x[1]) or x[2]]
local2 = [x for x in triples if x[0] and (x[1] or x[2])]
missing = lambda local: [x for x in source if x not in local]
assert (len(source), len(local1), len(local2)) == (7, 5, 3)
assert (1, 0, 0) in missing(local1) and (0, 1, 0) in missing(local2)
assert e["caca_age_link"] == "and"
assert e["consensus_ref"] != e["matching_bibliography_ref"]
assert e["caca_timing"] == e["abstract_timing"][1:]

true_months = [12 * F(x) for x in r["nejm_median_os_years"]]
labeled_months = list(map(F, r["csco_median_os_months"]))
assert [a/b for a, b in zip(true_months, labeled_months)] == [12, 12]
assert (sum(r["nejm_randomized_arms"]), r["evaluable"]) == (254, 251)

n = sum(t["molecular_groups"])
cl = t["conference_randomized_print"]
mt = t["mature_denominator"]
pt = t["printed_tissue_percentage"]
frac = lambda denom: F(100 * n, denom)
allowed = [m for m in range(n, 2 * cl + 1) if F(2 * pt - 1, 2) <= frac(m) < F(2 * pt + 1, 2)]
assert (n, min(allowed), max(allowed), sum(t["initial_randomized_arms_rt_tmz"])) == (351,478,484,477)
assert cl not in allowed and mt in allowed
assert t["statement_doi"] != t["source_doi"] and t["trial"] != t["statement_doi_landing_trial"]

out = {
    "e3f05": {
        "boolean_cases": len(triples), "abstract_or": len(source),
        "local_left_and_then_or": len(local1), "local_and_over_both": len(local2),
        "excluded_left_and_then_or": missing(local1), "excluded_and_over_both": missing(local2),
        "caca_printed_reference": e["consensus_ref"],
        "caca_matching_reference": e["matching_bibliography_ref"],
        "published_outcome_controls": [e["n"],e["codeleted_pct"],e["primary_pfs_p"],e["secondary_os_p"]]
    },
    "rtog9802": {
        "months_equivalent_to_published_years": [float(a) for a in true_months],
        "months_difference_from_trial": float(true_months[0]-true_months[1]),
        "months_difference_if_using_CSCO_labels": float(labeled_months[0]-labeled_months[1]),
        "randomized": sum(r["nejm_randomized_arms"]), "evaluable": r["evaluable"],
        "control_early_5y_os_print_gap_pp": r["wei_2015_early_5y_os_pct"][1]-r["shaw_2012_early_5y_os_pct"][1],
        "os_p_ASCO_crude_adjusted_then_NEJM": [r["asco_2014_os_p"],r["asco_2014_adjusted_os_p"],r["nejm_os_p"]]
    },
    "eortc22033": {
        "early_randomized": sum(t["initial_randomized_arms_rt_tmz"]), "shared_molecular_group_sum": n,
        "2024_molecular_pct": f"{float(frac(cl)):.8f}", "2026_molecular_pct": f"{float(frac(mt)):.8f}",
        "round_to_printed_pct_denominators": allowed,
        "data_statement_other_trial": t["statement_doi_landing_trial"]
    }
}
print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
