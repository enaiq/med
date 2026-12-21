#!/usr/bin/env node
"use strict";
const fs=require("node:fs");
const path=require("node:path");
const assert=require("node:assert/strict");
const {review:r,original:o}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")).as_printed;
const fmt=(x,d=8)=>Number(x.toFixed(d));
const parse=a=>a.map(Number);
const interval=(x,h)=>[Number(x)-h,Number(x)+h];
const publishedRatio=(pair)=>{
  const [s,d]=parse(pair), x=interval(s,.005), y=interval(d,.005);
  const k=o.mdc90_multiplier_factors[0]*Math.sqrt(2);
  const bound=x.map(v=>v*k), lower=Math.max(bound[0],y[0]), upper=Math.min(bound[1],y[1]);
  return {paper_SEM_MDC90:pair,mdc_center:fmt(s*k),mdc_from_SEM_rounding:bound.map(v=>fmt(v)),printed_mdc_interval:y.map(v=>fmt(v)),rounding_overlap:lower<upper};
};
const alphas=Object.values(o.table3_alpha).map(Number);
const sourceAlphaRange=[Math.min(...alphas),Math.max(...alphas)];
const z=parse(r.hong_cronbach_alpha_range), ci=parse(o.table5_last_row.within_ICC_95CI);
const metrics={
  scope:"Fixed published aggregate values; field comparison, not a regrade",
  study_link_positive_control:{review_reference:r.citation_hong,review_stroke_n:r.hong_stroke_sample,original_stroke_n:o.china_stroke_sample,sample_count_match:r.hong_stroke_sample===o.china_stroke_sample,independent_HK_reference:r.citation_hk_ocs},
  alpha_and_icc_role:{review_label:"Cronbach alpha",review_range:r.hong_cronbach_alpha_range,source_alpha_by_domain:o.table3_alpha,source_alpha_extent:sourceAlphaRange,ICC_point:o.table5_last_row.within_ICC,ICC_95CI:o.table5_last_row.within_ICC_95CI,endpoint_exact_matches:z.filter((v,i)=>v===ci[i]).length,review_minus_actual_alpha_endpoints:z.map((v,i)=>fmt(v-sourceAlphaRange[i])),source_table3_N:o.table3_n,source_table5_within_rater_N:o.table5_rater_n.within},
  structural_method:{reference:r.citation_hong,in_review_EFA_list:r.efa_refs.includes(r.citation_hong),in_review_CFA_list:r.cfa_refs.includes(r.citation_hong),reported_source_method:o.structure_method,final_factor_count:o.cfa_final_factors,final_fit:o.cfa_final_fit},
  measurement_error_reporting:{review_n:r.included_study_count,review_number_reported:r.declared_measurement_error_reporters,checked_contributing_source_count:1,lower_bound_reporters_with_table_evidence:1,between_rater:publishedRatio(o.table5_last_row.SEM_MDC90_between),within_rater:publishedRatio(o.table5_last_row.SEM_MDC90_within)}
};
assert.equal(metrics.study_link_positive_control.sample_count_match,true);
assert.deepEqual(metrics.alpha_and_icc_role.source_alpha_extent,[.30,.52]);
assert.equal(metrics.alpha_and_icc_role.endpoint_exact_matches,2);
assert.equal(metrics.structural_method.in_review_EFA_list,true);
assert.equal(metrics.structural_method.in_review_CFA_list,false);
assert.equal(metrics.structural_method.reported_source_method,"CFA");
assert(metrics.measurement_error_reporting.lower_bound_reporters_with_table_evidence>metrics.measurement_error_reporting.review_number_reported);
assert(metrics.measurement_error_reporting.between_rater.rounding_overlap&&metrics.measurement_error_reporting.within_rater.rounding_overlap);
console.log(JSON.stringify(metrics,null,2));
