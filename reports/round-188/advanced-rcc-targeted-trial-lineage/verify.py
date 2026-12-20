#!/usr/bin/env python3
"""Check printed differences using public aggregate inputs; no patient-level data."""

from decimal import Decimal as D
import json
from pathlib import Path


def gap(x):
    return D(x[0]) - D(x[1])


def main():
    d = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
    axis, arcc = d["axis"], d["arcc"]
    sun, sor, av, cal = d["sun"], d["sor"], d["avoren"], d["calgb90206"]
    assert sum(axis["random"]) == 723 and sum(axis["subgroup"]) == 251
    assert axis["cn15_segment_months"] == axis["first_subgroup_mPFS"][0]
    eps = D(axis["digit"])
    delta = gap(axis["first_subgroup_mPFS"])
    floor, ceil = delta - eps, delta + eps  # two half-unit rounding margins
    assert floor > 0 and axis["cn15_direction"] == "lower"
    assert gap(axis["update_subgroup_mPFS"]) > 0 and gap(axis["first_all_mPFS"]) > 0
    osi = [D(a)-D(b) for a,b in zip(axis["cn22_mOS"], axis["all_OS_final_and_eudract"])]
    assert osi == [D("0.0"), D("0.1")]
    assert arcc["cn15_phase"] == 2 and arcc["cn22_phase"] == arcc["source_phase"] == 3
    assert arcc["independent_east_asian_phase"] == 2
    assert sum(sun["random"]) == sun["cn22_n"] == 750
    assert sum(sor["random"]) == sor["cn22_n"] == 189
    assert sun["cn22_comparator"] == sor["cn22_comparator"] == "TNF-α"
    assert [sun["source_comparator"], sor["source_comparator"]] == ["IFN-α", "IFN-α-2a"]
    assert av["cn15_os_months"] == av["final_mOS"][0]
    assert av["cn15_reference_year"] < av["source_os_final_year"]
    assert sum(av["random"]) == 649 and sum(av["treated"]) == 641
    assert sum(cal["random"]) == 732
    print(json.dumps({
        "axis": {
            "all_randomized": sum(axis["random"]),
            "prior_cytokines_subgroup": sum(axis["subgroup"]),
            "subgroup_2011_median_difference_months": str(delta),
            "rounding_relaxed_difference_months": [str(floor), str(ceil)],
            "subgroup_2012_median_difference_months": str(gap(axis["update_subgroup_mPFS"])),
            "cn22_minus_final_os_medians": [str(v) for v in osi]
        },
        "arcc": {
            "cn15_and_primary_phase": [arcc["cn15_phase"], arcc["source_phase"]],
            "primary_n": arcc["randomized"],
            "independent_phase2_n": arcc["independent_east_asian_n"]
        },
        "two_cn22_trial_comparators": {
            "guideline": [sun["cn22_comparator"], sor["cn22_comparator"]],
            "primary": [sun["source_comparator"], sor["source_comparator"]],
            "separate_trial_n": [sum(sun["random"]), sum(sor["random"])]
        },
        "av_and_cal": {
            "av_randomized_vs_treated": [sum(av["random"]), sum(av["treated"])],
            "av_PFS_and_OS_median_gaps": [str(gap(av["first_mPFS"])), str(gap(av["final_mOS"]))],
            "cal_randomized": sum(cal["random"]),
            "cal_PFS_and_OS_median_gaps": [str(gap(cal["first_mPFS"])), str(gap(cal["final_mOS"]))]
        }
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
