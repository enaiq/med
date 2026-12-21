"""R267: exact conditional count checks and pooled aggregate age statistics."""
from decimal import Decimal as D, ROUND_HALF_UP
import json
from pathlib import Path

source=json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text())
h,z=source["hu"],source["zhao"]
n=h["n_table"]
ns=h["table_groups"]
classes=[sum(h["printed_classes_low"]),sum(h["printed_classes_high"])]
assert classes == ns and sum(ns) == n == sum(h["classes_display_order"])
assert h["method_groups"][0] == ns[0] and h["method_groups"][1] - ns[1] == 1

def ds(xs):
    return [D(str(x)) for x in xs]

r=lambda v,q: str(v.quantize(D(q), rounding=ROUND_HALF_UP))
class_pct=[r(D(k)*100/n,".1") for k in h["classes_display_order"]]
assert class_pct == h["class_percent_printed"]
means,sds=ds(h["age_group_mean"]),ds(h["age_group_sd"])
m=sum(k*a for k,a in zip(ns,means))/n
v=sum((k-1)*s*s+k*(a-m)**2 for k,a,s in zip(ns,means,sds))/(n-1)
sd=v.sqrt()
assert [r(m,".01"),r(sd,".01")] == [h["age_table_total_mean"],h["age_table_total_sd"]]
assert ds(h["age_results_total"]) == ds([h["age_table_total_mean"],h["age_table_total_sd"]])

pre_total=sum(z["pre_match_table_counts_named"])
post_total=sum(z["post_match_table_counts"])
assert pre_total == z["abstract_total"] == z["results_3_1_total"]
assert post_total == z["post_match_results_count"]
assert sum(z["registry_model_split"]) == z["pre_match_table_counts_named"][0]
assert pre_total-z["pre_match_survival_paragraph_count"] == 1000

print(json.dumps({
"hu":{"method_groups_sum":sum(h["method_groups"]),"table_groups_sum":sum(ns),
      "class_groups_sum":classes,"result_percentages_recomputed":class_pct,
      "age_pooled_mean_years":r(m,".000000000"),"age_pooled_sample_sd_years":r(sd,".000000000"),
      "age_summary_labels":[h["age_table_label"],h["age_results_label"]],
      "separately_labelled_margin_count":h["distinct_margin_count"]},
"zhao":{"prematch_table_denominator":pre_total,"prematch_survival_paragraph_denominator":z["pre_match_survival_paragraph_count"],
        "denominator_difference_if_same_analysis_pool":pre_total-z["pre_match_survival_paragraph_count"],
        "matched_count":post_total,"registry_model_split_sum":sum(z["registry_model_split"]),
        "clinical_external_validation_n":z["local_external_validation"]}
},ensure_ascii=False,sort_keys=True,indent=2))
