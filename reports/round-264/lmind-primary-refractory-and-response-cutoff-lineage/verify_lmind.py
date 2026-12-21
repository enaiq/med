import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

try:
    evidence = INPUT
except NameError:
    evidence = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))


def rounded_percent(k, n, places):
    return format((Decimal(k) * 100 / n).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP), "f")


definition = evidence["definition"]
versions = evidence["versions"]
domestic = evidence["domestic"]
assert definition["initial_window_months"] < definition["revised_window_months"]
assert rounded_percent(definition["primary_refractory_by_revised_definition_n"], definition["full_analysis_n"], 1) == definition["published_percentage"]
assert [item["cutoff"] for item in versions] == sorted(set(item["cutoff"] for item in versions))
for item in versions:
    assert item["n"] == definition["full_analysis_n"]
    assert item["cr_n"] + item["pr_n"] == item["orr_n"]
    for category in ("orr", "cr", "pr"):
        assert rounded_percent(item[f"{category}_n"], item["n"], item["places"]) == item[f"{category}_percent"]
    print(item["id"], item["cutoff"], item["orr_percent"], item["cr_percent"])
primary, _, final = versions
assert final["doi"] == domestic["actual_reference_doi"]
assert all(domestic["printed"][k] == primary[k] and primary[k] != final[k] for k in ("orr_percent", "cr_percent"))
assert all(domestic["printed"][k] == final[k] for k in ("median_pfs_months", "median_os_months"))
print("primary-refractory:", definition["primary_refractory_by_revised_definition_n"], "/", definition["full_analysis_n"], "=", definition["published_percentage"] + "%")
