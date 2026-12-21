import json

printed_97k = 97135
reported_eligibility_losses = [1045, 2462, 2328, 15759]
published_enrolled = 75541
published_groups = {
    "primary_renal_leiomyosarcoma": 140,
    "kidney_clear_cell_carcinoma": 75401,
}
matched_lms_loss = 54
published_lms_in_matching = 86
loss_sum = sum(reported_eligibility_losses)
once = printed_97k - loss_sum
assert loss_sum == 21594
assert printed_97k - published_enrolled == loss_sum
assert once == sum(published_groups.values()) == published_enrolled
assert published_groups["primary_renal_leiomyosarcoma"] - matched_lms_loss == published_lms_in_matching
print(json.dumps({
    "patient_selection_label": {
        "as_printed": "97,135 identified after excluding four categories",
        "printed_97k_count": printed_97k,
        "printed_exclusions_in_order": reported_eligibility_losses,
        "sum_of_published_exclusions": loss_sum,
        "published_final_n": published_enrolled,
        "printed_97k_to_final_difference": printed_97k - published_enrolled,
        "if_97k_is_before_those_exclusions_with_one_subtraction_per_category": once,
        "published_final_histology_groups": published_groups
    },
    "within_article_count_control": {
        "renal_lms_full": published_groups["primary_renal_leiomyosarcoma"],
        "baseline_missing_excluded_before_matching": matched_lms_loss,
        "lms_reported_as_available_for_matching": published_lms_in_matching
    }
}, indent=2))
