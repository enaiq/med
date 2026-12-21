"""Clinical publication aggregates for R255 (standard library only)."""
import json
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

d = json.loads(Path(__file__).with_name("aggregate-inputs.json").read_text(encoding="utf-8"))
g, l, u = d["guo"], d["li"], d["ueyama_2021"]
z = g["depth"]
def pct(n, den):
    return str((Decimal(n)*100/Decimal(den)).quantize(Decimal(".01"), rounding=ROUND_HALF_UP))

total = g["lesions"]
assert sum(z.values()) == total == sum(g["site_counts"].values())
deep = z["submucosa"]+z["muscularis_propria"]+z["serosa"]
shallow = z["mucosa_only"]+z["muscularis_mucosae"]
assert (deep, shallow, z["unknown"]) == (220,72,30)
assert total - g["morphology_unknown"] == g["morphology_denominator"]
a = l["abstract"]["superficial_elevated"]
b = l["results"]["type_0_IIa_superficial_elevated"]
assert all(sum(l[x].values()) == l["n"] for x in ["abstract","results","discussion"])
assert b == l["discussion"]["type_0_IIa_flatly_elevated"]
p = g["chief_cell_n"]
threshold = Decimal(g["prior_reported_strict_percent_lower_bound"])
eligible = [n for n in range(p,total+1) if Decimal(p)*100/n > threshold]
assert eligible == [241,242,243]
assert all(y < year for y in g["classification_reference_years"].values()
           for year in g["classification_years_as_printed"])
assert list(u["classification_original_reference_years"].values()) == g["classification_years_as_printed"]
assert u["prior_references_years"]["2"] == g["classification_reference_years"]["4"]
assert u["guo_reference_4_same_as_own_ref_2"] is True

print(json.dumps({
    "guo_depth_total": total,
    "guo_depth_known": total-z["unknown"],
    "depth_necessary_condition": {"known_met_count": deep, "known_shallower_count": shallow,
        "unknown_count": z["unknown"], "among_known_pct": pct(deep,total-z["unknown"]),
        "total_denominator": total, "count_interval": [deep,deep+z["unknown"]],
        "percent_interval": [pct(deep,total),pct(deep+z["unknown"],total)]},
    "guo_site_and_shape_controls": {"site_counts_total":sum(g["site_counts"].values()),
        "shape_available_lesions":g["morphology_denominator"],
        "elevated_among_available_pct":pct(g["morphology_elevated"],g["morphology_denominator"])},
    "guo_chief_cell": {"reported_count":p,"all_lesion_pct":pct(p,total),
        "strictly_above_99_pct_fixed_numerator_denominators":eligible,
        "min_outside_denominator_at_fixed_numerator":total-max(eligible)},
    "li_label_comparison": {"n":l["n"],"abstract_elevated_count":a,"results_type_0_IIa_count":b,
        "abstract_elevated_pct":pct(a,l["n"]),"results_type_0_IIa_pct":pct(b,l["n"]),
        "difference_count":b-a,"difference_percentage_points":pct(b-a,l["n"])},
    "publication_lineage": {"Guo_classification_cited_reference_years":g["classification_reference_years"],
        "stated_classification_years":g["classification_years_as_printed"],
        "Ueyama_original_reference_years":u["classification_original_reference_years"],
        "Ueyama_prior_reuse_stated_for_two_earlier_references":u["number_previously_analysed_stated"],
        "Guo_ref_4_matches_Ueyama_2021_ref_2":u["guo_reference_4_same_as_own_ref_2"],
        "Guo_actual_duplicate_count":None}
},indent=2,ensure_ascii=False))
