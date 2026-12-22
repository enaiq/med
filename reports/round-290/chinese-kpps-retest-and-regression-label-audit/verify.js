/* Compare printed labels and the public baseline count cross-reference. */
"use strict";
const fs = require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const z=x.application,m=x.validation,r=x.review;
const observed=100*z.baseline_pain_n/z.baseline_n;
const retest={printed_method:m.test_retest_methods_statistic,printed_result_measure:m.test_retest_results_statistic,result_inequality:m.test_retest_results_inequality,result_threshold:m.test_retest_results_threshold,printed_labels_are_distinct:m.test_retest_methods_statistic!==m.test_retest_results_statistic};
const b={printed_baseline_model:z.baseline_adjustment_printed.model,printed_baseline_effect_label:z.baseline_adjustment_printed.measure,printed_followup_model:z.followup_change_printed.model,printed_followup_effect_label:z.followup_change_printed.measure,printed_followup_effect:z.followup_change_printed.value,printed_followup_p:z.followup_change_printed.p};
const baseline_citation_control={original_num:z.baseline_pain_n,original_n:z.baseline_n,pct:observed,review_n:r.table_2_sample_n,review_pct:r.table_2_pain_percent,exact_original_doi_agrees:r.references_original_doi===z.doi,exact_n_and_pct_agree:z.baseline_n===r.table_2_sample_n&&observed===r.table_2_pain_percent};
if(!retest.printed_labels_are_distinct||!baseline_citation_control.exact_original_doi_agrees||!baseline_citation_control.exact_n_and_pct_agree) throw Error("Public label/citation validation failed");
console.log(JSON.stringify({retest,model_labels:b,baseline_citation_control,publication_role_only:true},null,2));
