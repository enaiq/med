"""Reproduce public arm counts, reciprocal estimates, and analysis contrasts."""
import json
import sys
from decimal import Decimal as D, ROUND_HALF_UP
from pathlib import Path


def rounded(x, places):
    return x.quantize(D(10) ** -places, rounding=ROUND_HALF_UP)


def main(e):
    sw = e["swog8710"]
    included = sum(sw["comparison"].values())
    assert sw["enrolled"] - included == sw["found_ineligible"] == 10
    hr = D(sw["hr"])
    reversed_hr = D(1) / hr
    reversed_ci = [D(1) / D(x) for x in reversed(sw["hr95"])]
    reduction = (1 - reversed_hr) * 100
    rounding_bounds = [(1 - D(1) / (hr + h)) * 100 for h in (-D("0.005"), D("0.005"))]
    assert rounded(reduction, 0) == D(sw["erratum_decrease_percent"])
    assert D(sw["tcr_decrease_percent"]) > rounding_bounds[1]
    print(f"SWOG enrolled={sw['enrolled']} compared={included}; surgery/combination HR={hr}")
    print(f"SWOG combination/surgery HR={reversed_hr:.7f}, interval=[{reversed_ci[0]:.7f},{reversed_ci[1]:.7f}], reduction={reduction:.7f}%")
    print(f"SWOG reduction under display rounding={rounding_bounds[0]:.7f}% to {rounding_bounds[1]:.7f}%")
    b = e["ba06"]
    assert sum(b["randomized"]) == b["total"] == 976
    assert b["tcr_table_reference"]["actual_trial_id"] != b["trial_id"]
    assert b["tcr_results_paragraph_reference"]["actual_trial_id"] == b["trial_id"]
    print(f"BA06 total={b['total']}; printed reference 5={b['tcr_table_reference']['actual_trial_id']}")
    a = e["ev304"]
    fields = [a[k] for k in ("tcr_grade3plus", "nejm_grade3plus", "asco_grade3plus")]
    assert all(x["percent"] == ["75.7", "67.2"] for x in fields)
    assert len({x["field"] for x in fields}) == 3
    print("EV-304 printed percentages 75.7/67.2; labels TRAE / any-cause AE / TEAE")
    v = e["ev303"]
    base, itt2 = v["registered_baseline"], v["itt2"]
    assert base["A"] + base["B"] + base["C"] == base["total"] == 595
    assert itt2["C"] + itt2["B"] == itt2["total"] == v["tcr_table"]["total_column"] == 344
    gap = base["total"] - itt2["total"]
    assert base["C"] == itt2["C"]
    assert gap == base["A"] + (base["B"] - itt2["B"]) == 251
    assert v["nejm_grade3plus_any_cause_percent"] == v["tcr_grade3plus_all_cause_percent"]
    p = D(100) * v["B_adjuvant_nivolumab"] / itt2["B"]
    assert rounded(p, 1) == D(v["ema_B_adjuvant_nivolumab_pct_written"])
    assert rounded(p, 0) == v["dailymed_B_adjuvant_nivolumab_pct_written"]
    print(f"EV-303 total difference={gap}={base['A']}+{base['B']-itt2['B']}; subsequent nivolumab {v['B_adjuvant_nivolumab']}/{itt2['B']}={p:.7f}%")
    primary, alternate = v["efs_primary"], v["efs_sensitivity2"]
    assert primary["n"] == alternate["n"] == [itt2["C"], itt2["B"]]
    p_events, a_events = primary["events"], alternate["events"]
    changes = [a-b for a,b in zip(p_events, a_events)]
    assert changes == [12, 24] and sum(changes) == sum(p_events) - sum(a_events) == 36
    print(f"EFS same cutoff {v['itt2_primary_cutoff']}: event totals {sum(p_events)} to {sum(a_events)}; counts change {changes}; HR {primary['hr']} to {alternate['hr']}")
    f = e["us_scope"]
    assert set(f["qualifiers_at_first_approval"]) < set(f["qualifiers_in_first_trial"])
    assert f["approval_first_date"] < f["media_date"] < f["later_approval_date"]
    assert f["first_trial"] == v["trial"] and f["later_trial"] == a["trial"]
    print("US scope dates/indication subsets OK; distinct pivotal trial IDs")
    print("OK")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        evidence = json.load(sys.stdin)
    else:
        evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(evidence)
