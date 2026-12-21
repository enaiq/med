"""Reproduce publicly printed CheckMate 017 field comparisons offline."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

sources = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))["sources"]
cn, ne, a = (sources[k] for k in ("china_2015", "primary_nejm", "primary_asco"))
loc, cmr, sp = (sources[k] for k in ("china_2020", "cmr_2019", "sponsor_2016_two_year"))
assert cn["reference_11_doi"] == loc["reference_38_doi"] == ne["doi"]
assert cn["n_randomized"] == sum(ne["arm_n"]) == 272
assert ne["arm_n"] == a["arm_n"] == sources["fda_table"]["arm_n"]
assert sum(ne["safety_arm_n"]) == 260
assert cn["pfs_median_months"] == ne["pfs_median_months"] == a["pfs_median_months"]
assert cn["pfs_hr"] == ne["pfs_hr"] == a["pfs_hr"]
assert cn["os_hr"] == ne["os_hr"] == a["os_hr"] == cmr["os_hr"] == loc["os_hr"]
assert ne["os_median_months"] == a["os_median_months"] == [9.2, 6.0]


def difference(x):
    return Decimal(str(x[0])) - Decimal(str(x[1]))


assert difference(cn["os_median_months"]) == Decimal("2.7")
assert difference(ne["os_median_months"]) == Decimal("3.2")
assert difference(ne["os_median_months"]) - difference(cn["os_median_months"]) == Decimal("0.5")
assert loc["os_median_ci95_months"] == sp["os_median_ci95_months"]
assert loc["os_hr_ci95"] == ne["os_hr_ci95"] == a["os_hr_ci95"] == [0.44, 0.79]
initial_upper = Decimal(str(ne["os_median_ci95_months"][0][1]))
later_upper = Decimal(str(sp["os_median_ci95_months"][0][1]))
assert initial_upper - later_upper == Decimal("0.7")
assert cmr["reference_8_doi"] == a["doi"]
assert cmr["os_hr_ci95"] == [0.43, 0.81]
assert cmr["os_hr_ci95"] != a["os_hr_ci95"]
assert cmr["pfs_hr_ci95"] == a["pfs_hr_ci95"]
assert sources["canada_18_month_update"]["os_hr"] == ne["pfs_hr"]
assert sources["canada_18_month_update"]["os_hr_ci95"] != ne["pfs_hr_ci95"]
for n, d, p in zip(ne["orr_n"], ne["arm_n"], cn["orr_pct_whole"]):
    reproduced = (100 * Decimal(n) / d).quantize(Decimal("1"), rounding=ROUND_HALF_UP)
    assert reproduced == p

paired = [sources["vokes_2018"], sources["checkmate_078"]]
assert [r["doi"] for r in sources["fr_2025"]["cited_examples"]] == [s["doi"] for s in paired]
assert all(s["arm_labels"] == ["nivolumab", "docetaxel"] and not s["joint_treatment_arm"] for s in paired)
print("2015 median OS arm-pair and simple difference (months):", cn["os_median_months"], difference(cn["os_median_months"]),
      "vs primary", ne["os_median_months"], difference(ne["os_median_months"]))
print("2020 median-OS CI upper bound, early vs later:", initial_upper, later_upper)
print("2019 printed vs cited interval:", cmr["os_hr_ci95"], a["os_hr_ci95"])
print("2025 cited trial arms:", [s["arm_labels"] for s in paired])
print("CheckMate 017 source checks passed")
