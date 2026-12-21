import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

try:
    e = INPUT
except NameError:
    e = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))

expected_diffs = {"全部随机": Decimal("1.9"), "部分铂敏感亚组，既往治疗结束后间隔>6至≤12月": Decimal("0.6")}
assert e["prior_abstract"]["p"] == e["author_analyses"][0]["p_for_superiority"]
for domestic, primary in zip(e["consensus"]["same_paragraph_rows"], e["author_analyses"]):
    assert domestic["ref"] == primary["reference_num"]
    assert domestic["doi_known_from_actual_reference"] == primary["doi"]
    assert sum(primary["arms"]) == primary["n"]
    assert domestic["median_pfs_months"] == primary["median_pfs_months"]
    assert Decimal(primary["hr"]).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP) == Decimal(domestic["printed_hr"])
    assert domestic["printed_p_test_label"] is None and domestic["printed_p"] == "<0.001"
    assert Decimal(primary["p_for_superiority"]) > Decimal(domestic["printed_p"][1:])
    cd, cp = map(Decimal, primary["median_pfs_months"])
    delta = cd - cp
    assert expected_diffs[primary["analysis"]] == delta
    print(f"[{domestic['ref']}] n={primary['n']}; median difference={delta} mo; printed P{domestic['printed_p']}; original superiority P={primary['p_for_superiority']}")
