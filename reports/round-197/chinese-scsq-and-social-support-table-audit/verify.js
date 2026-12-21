"use strict";
const fs=require("node:fs");
const path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const sum=a=>a.reduce((s,x)=>s+x,0), round2=x=>Math.round(100*x)/100;
const half=.005;
function addIntWindow(mean,n){
 const vals=[];
 for(let k=Math.ceil(n*(mean-half)-1e-10);k<n*(mean+half)-1e-10;k++)vals.push(k);
 return vals;
}
function scalingCheck(row){
 const scaled=[(row.score_sd-half)/row.n_items,(row.score_sd+half)/row.n_items];
 const printed=[row.item_mean_sd-half,row.item_mean_sd+half];
 return {scaled,printed,overlap:Math.min(scaled[1],printed[1])-Math.max(scaled[0],printed[0])>1e-12};
}
const s=x.social_support,p=x.positive_coping,d=x.demographics,N=x.reported_sample_n;
const neededItems=[(p.score_mean-half)/(p.item_mean+half),(p.score_mean+half)/(p.item_mean-half)];
const candidates=Array.from({length:p.maximum_item_count},(_,i)=>i+1).filter(n=>neededItems[0]<=n&&n<=neededItems[1]);
const integersForOneDecimalPercent=(v,n)=>Array.from({length:n+1},(_,i)=>i).filter(i=>Math.round(1000*i/n)===Math.round(10*v));
const ordinaryF=(f,dfDen)=>Math.exp(-.5*dfDen*Math.log1p(2*f/dfDen));
const inverseOrdinaryF=(p,dfDen)=>dfDen/2*Math.expm1(-2/dfDen*Math.log(p));
const df2=N-d.education_n.length;
const results={
 support:{subscale_means_sum:round2(sum(s.subscale_means)),difference:round2(sum(s.subscale_means)-s.total_mean),difference_wide_rounding_interval:[round2(sum(s.subscale_means)-s.total_mean-4*half),round2(sum(s.subscale_means)-s.total_mean+4*half)],subjective_mean_over_printed_max:round2(s.subscale_means[0]-s.subjective_max),integer_sums_by_printed_mean:[s.total_mean,...s.subscale_means].map(v=>addIntWindow(v,N)),normalization_positive_controls:s.rows.map(r=>({role:r.role,...scalingCheck(r)}))},
 coping:{implied_item_count_interval:neededItems,integer_item_count_candidates:candidates,sd_if_same_personwise_average:scalingCheck({...p,n_items:candidates[0]})},
 demographics:{marriage_count_percent:d.marriage_n.map(i=>100*i/N),marriage_count_candidates_from_print_pct:d.printed_marriage_pct.map(v=>integersForOneDecimalPercent(v,N)),relationship_n_sum:sum(d.relationship_n),relation_other_count_candidates_from_print_pct:integersForOneDecimalPercent(d.printed_relationship_pct[2],N),older_complete_integer_median_compatible:d.older_group_n%2===0||Number.isInteger(d.older_group_median),younger_complete_integer_median_compatible:d.younger_group_n%2===0||Number.isInteger(d.younger_group_median),education_number_of_groups:d.education_n.length,education_ordinary_f_df:[d.education_n.length-1,df2],education_ordinary_f_p:ordinaryF(d.printed_education_f_label,df2),ordinary_f_p_range_if_label_rounded_to_integer:[ordinaryF(d.printed_education_f_label+.5,df2),ordinaryF(d.printed_education_f_label-.5,df2)],ordinary_f_if_printed_p_exact:inverseOrdinaryF(d.printed_education_p,df2)}
};
console.log(JSON.stringify(results,null,2));
