"use strict";
const fs=require("node:fs"),path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {yang,wu}=I;
const q=yang.auc,m=q.mci_results.flat(),d=q.dementia_results.flat();
const minmax=(v)=>[Math.min(...v),Math.max(...v)];
const r=(x,k=12)=>Number(x.toFixed(k));
const n=yang.n, groups=yang.mmse.groups;
const a=groups[0], b=groups[1], c=groups[2];
const half=0.5*10**(-yang.mmse.printed_precision);
const m0=Number(yang.mmse.overall_mean), meanHigh=m0+half;
const mciMin=b.classification_score_min, normalMean=a.classification_score_min;
const muD=(n*meanHigh-a.n*normalMean-b.n*mciMin)/c.n;
const B=a.n*(normalMean-meanHigh)**2+b.n*(mciMin-meanHigh)**2+c.n*(muD-meanHigh)**2;
// At fixed grand mean: derivative with respect to mci mean is 2*n_mci*(mci mean - mu_dementia)>0.
// With mci mean at its minimum: derivative with respect to grand mean is 2*n_total*(mu_dementia-grand mean)<0.
const out={
 education_auc:{
  mci_results_range:minmax(m),mci_abstract_range:q.mci_abstract_range,mci_discussion_range:q.mci_discussion_range,
  mci_results_to_discussion_range_gap:r(q.mci_discussion_range[0]-Math.max(...m)),
  mci_unified_reverse_direction_complement_range:minmax(m.map(a=>r(1-a))),
  mci_pairs_whose_complements_equal_discussion_endpoints:m.filter(x=>q.mci_discussion_range.includes(r(1-x))).map(x=>[x,r(1-x)]),
  dementia_abstract_range:q.dementia_abstract_range,dementia_all_eight_range:minmax(d),dementia_other_seven_range:minmax(d.slice(0,-1)),
  dementia_above_16_education_auc:d.at(-1)
 },
 conditional_mmse_moment:{
  counts_summed:groups.reduce((s,g)=>s+g.n,0),loose_rounding_upper_mean:r(meanHigh),fixed_normal_mean:normalMean,mci_bound:mciMin,
  implied_dementia_mean_at_bound:r(muD),between_group_sum_squares_lower:r(B),
  sample_sd_lower:r(Math.sqrt(B/(n-1))),population_sd_lower:r(Math.sqrt(B/n)),
  reported_sd_rounding_upper:r(Number(yang.mmse.overall_sd)+half)
 },
 flow_controls:{yang_after_consent_and_exclusions:yang.consented-yang.analysis_excluded,wu_after_stated_exclusions:wu.followup_respondents-wu.exclusion_reported_counts.reduce((s,x)=>s+x,0)}
};
if(out.conditional_mmse_moment.population_sd_lower<=out.conditional_mmse_moment.reported_sd_rounding_upper||
  !(out.education_auc.mci_results_to_discussion_range_gap>0)||d.at(-1)!==0.73||
  out.flow_controls.yang_after_consent_and_exclusions!==n||out.flow_controls.wu_after_stated_exclusions!==wu.analysis_n)throw Error("checkpoints");
console.log(JSON.stringify(out,null,2));
