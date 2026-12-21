#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const {original_clinical:x,source_2011}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {PM,RM}=x.domain_counts, N=x.participants;
const r=(v,d=8)=>Number(v.toFixed(d));
function integerMeanTotals(n,mean,length) {
 const p=Number(mean.replace(".",""));
 const [min,max]=x.item_scale_endpoints.map(x=>x*length*n);
 return Array.from({length:max-min+1},(_,j)=>j+min).filter(z=>200*z>=(2*p-1)*n&&200*z<(2*p+1)*n);
}
function countMatch(n,p) {
 return Array.from({length:n+1},(_,i)=>i).filter(k=>200*k>=(2*p-1)*n&&200*k<(2*p+1)*n);
}
const groupTotals=x.table1.map(g=>{
 const a=integerMeanTotals(g.n,g.PM,PM), b=integerMeanTotals(g.n,g.RM,RM), c=integerMeanTotals(g.n,g.TOTAL,PM+RM);
 return {CDR:g.CDR,n:g.n,PM_group_sum_candidates:a,RM_group_sum_candidates:b,TOTAL_group_sum_candidates:c,PM_RM_combined_candidate_count:a.flatMap(p=>b.map(q=>p+q)).filter(q=>c.includes(q)).length,item_mean_from_printed_subscale_mean:{PM:r(Number(g.PM)/PM),RM:r(Number(g.RM)/RM)}};
});
const table6=x.table6.footnote,m=x.primary_label_corroboration.methods;
const [n0,n05,n1]=x.table1.map(g=>g.n), diag=x.clinical_probable_AD;
const scenarios=[["CDR_0.5_and_1_v_CDR_0",n05+n1,n0],["CDR_1_v_CDR_0_and_0.5",n1,n0+n05],["probable_AD_count_v_all_remaining",diag,N-diag]];
const matches=scenarios.map(([name,positive,negative])=>{
 const integer=Object.fromEntries(Object.entries(x.table4).map(([field,row])=>[field,{TP_count_candidates:countMatch(positive,row.Se_percent),TN_count_candidates:countMatch(negative,row.Sp_percent)}]));
 return {name,positive,negative,integer,all_six_rates_compatible:Object.values(integer).every(v=>v.TP_count_candidates.length>0&&v.TN_count_candidates.length>0)};
});
const results={
 definitions:{normal:m,corroborating_fields:Object.keys(x.primary_label_corroboration),reversed_footnote:table6,number_of_reversed_labels:["PM","RM"].filter(k=>m[k]!==table6[k]).length,table6_step2_addition:x.table6.step2_added,B:x.table6.added_B,standardized_beta:x.table6.added_standardized_beta,Delta_R2:x.table6.step2_delta_R2},
 sample:{clinical_minimum_age:x.min_age,clinical_n:N,source_2011,nonoverlapping_CDR_counts:[n0,n05,n1],reported_probable_AD_n:diag},
 scale_additivity_positive_control:groupTotals,
 integer_ROC_scenarios_not_actual_classification:matches,
 nearest_integer_specificity_21:[17,18].map(k=>({count:k,percent:r(100*k/n0)}))
};
assert.equal(n0+n05+n1,N);
assert.equal(results.definitions.number_of_reversed_labels,2);
assert(Object.values(x.primary_label_corroboration).every(v=>v.PM===m.PM&&v.RM===m.RM));
assert(groupTotals.every(z=>z.PM_RM_combined_candidate_count===1&&z.item_mean_from_printed_subscale_mean.PM>z.item_mean_from_printed_subscale_mean.RM));
assert.deepEqual(matches[0].integer.TOTAL.TN_count_candidates,[]);
assert.deepEqual(matches[0].integer.PM.TN_count_candidates,[19]);
assert(matches[1].all_six_rates_compatible&&matches[2].all_six_rates_compatible);
console.log(JSON.stringify(results,null,2));
