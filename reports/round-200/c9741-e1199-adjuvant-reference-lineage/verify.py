"""Recheck the published aggregate fields using Python 3 and decimal arithmetic."""
import json
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

v = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
cn, c, ext = [v[key] for key in ("chinese_calgb_report", "c9741_first_report", "c9741_long_abstract")]
notice, early, late, official_cn = [v[key] for key in ("chinese_e1199_notice", "e1199_initial", "e1199_long_abstract", "chinese_breast_taxane_consensus")]
assert cn["relative_reductions_percent"] == c["relative_reductions_percent"]
assert cn["groups"] != c["groups"]
assert c["interaction_significant"] is False and ext["interaction_significant"] is False
for key in ("four_year_dfs_percent", "overall_dfs_effect", "overall_os_effect"):
    assert cn[key] == c[key]
assert notice["reported_P1_superior_to"] != notice["later_paragraph_reference"]
assert notice["later_paragraph_reference"] == late["reference"] == official_cn["reference"]
assert set(late["estimate"]) == set(official_cn["comparison_arms"])

def round_text(x, n=2):
    return str(x.quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))

inverse = {k:round_text(Decimal(1)/Decimal(val)) for k,val in early["P3_over_P1"].items()}
assert inverse == notice["earlier_P1_effects_P1_over_P3"]
subgroup_delta_points = c["relative_reductions_percent"][0] - c["relative_reductions_percent"][1]
assert subgroup_delta_points == 13
early_size_difference = early["registered_before_eligibility_n"]-early["eligible_n"]
later_size_difference = late["eligible_n"]-early["eligible_n"]
assert early_size_difference == 102 and later_size_difference == 4
delta_point_estimates = {k:round_text(Decimal(late["estimate"]["P1"][k])-Decimal(late["estimate"]["D3"][k])) for k in ("DFS","OS")}
assert delta_point_estimates == {"DFS":"0.05","OS":"0.01"}
res = {
    "C9741_identical_reductions_percent":cn["relative_reductions_percent"],
    "C9741_domestic_subgroup_labels":cn["groups"],
    "C9741_first_report_subgroup_labels":c["groups"],
    "C9741_subgroup_point_estimates_gap_pp_not_interaction_test":subgroup_delta_points,
    "C9741_early_and_12y_interaction_labels_both_nonsignificant":[not c["interaction_significant"],not ext["interaction_significant"]],
    "E1199_one_common_reference":late["reference"],
    "E1199_headline_comparator":notice["reported_P1_superior_to"],
    "E1199_shared_control_point_differences_not_head_to_head":delta_point_estimates,
    "E1199_initial_inverse_rounded_P1_over_P3":inverse,
    "E1199_initial_enrolled_minus_eligible":early_size_difference,
    "E1199_longer_eligible_minus_initial_eligible":later_size_difference
}
print(json.dumps(res, ensure_ascii=False, indent=2, sort_keys=True))
