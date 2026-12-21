"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const t=x.tan, n=t.n, model=t.model2;
const sum=arr=>arr.reduce((a,b)=>a+b,0);
const rounding=(v,h)=>[v-h,v+h];
const intersects=(a,b)=>Math.max(a[0],b[0])<=Math.min(a[1],b[1]);
function mathTab1(rows){
 const h=t.tab1.score_half;
 const tab=rows.map(z=>{
  const expectedMean=rounding(z.total_mean,h).map(v=>v/z.n_items);
  const expectedSD=rounding(z.total_sd,h).map(v=>v/z.n_items);
  const printMean=rounding(z.item_mean,h),printSD=rounding(z.item_sd,h);
  return {
    name:z.name,n_items:z.n_items,
    center_mean_average:z.total_mean/z.n_items,
    center_sd_average:z.total_sd/z.n_items,
    total_div_items_mean_interval:expectedMean,item_mean_display:printMean,
    mean_compatible:intersects(expectedMean,printMean),
    total_div_items_sd_interval:expectedSD,item_sd_display:printSD,
    sd_compatible:intersects(expectedSD,printSD)
  };
 });
 const sub=rows.slice(1);
 return {total_printed_mean:rows[0].total_mean,sum_subdomain_mean_centers:sum(sub.map(z=>z.total_mean)),rows:tab};
}
function upperEntropy(counts,probabilityPct){
 if(sum(counts)!==n)throw Error("inconsistent input group total");
 const maxp=probabilityPct.map(x=>Math.min(1,(x+model.probability_pct_half)/100));
 let error=sum(counts.map((nk,k)=>nk*(1-maxp[k])))/n;
 return {class_counts:counts,max_avg_assignment_probabilities:maxp,
   min_avg_misclassification_probability:error,max_overall_average_correct_p:1-error,
   standard_relative_entropy_upper:1-2*error};
}
const e=rounding(model.published_relative_entropy,model.entropy_half);
const e1=upperEntropy(model.class_counts,model.assigned_mean_probabilities_pct);
const e2=upperEntropy(model.class_counts.slice().reverse(),model.assigned_mean_probabilities_pct);
function ic(z,i){
 const pn=Math.round((z.bic-z.aic)/(Math.log(n)-2));
 const d0=(Math.log(n)-2)*pn,dS=(Math.log((n+2)/24)-2)*pn;
 const o={
  classes:z.k,ordinary_parameter_count:pn,printed_BIC_minus_AIC:z.bic-z.aic,recalc_BIC_minus_AIC:d0,
  published_aBIC_minus_AIC:z.abic-z.aic,recalc_aBIC_minus_AIC:dS,
  BIC_diff_compatible_at_three_result_decimals: Math.abs(z.bic-z.aic-d0)<=.00100001,
  aBIC_diff_compatible_at_three_result_decimals: Math.abs(z.abic-z.aic-dS)<=.00100001,
 };
 if(i>0)o.step_decreases=Object.fromEntries(["aic","bic","abic"].map(k=>[k,t.tab2[i-1][k]-z[k]]));
 return o;
}
function x2(z){
 const rowS=z.counts.map(sum), cS=[0,1].map(c=>sum(z.counts.map(r=>r[c])));
 if(sum(rowS)!==n)throw Error("inconsistent table total");
 const Q=sum(z.counts.map((r,i)=>sum(r.map((v,j)=>{
  const m=rowS[i]*cS[j]/n;return (v-m)**2/m;
 }))));
 return {name:z.name,statistic:Q,n:sum(rowS),df:z.counts.length-1,
  printed_statistic:z.published_x2,agrees_after_rounding:Number(Q.toFixed(3))===z.published_x2};
}
const out={
 response_rate_pct:100*t.n/t.distributed,
 model2_entropy:{
  printed_entropy:model.published_relative_entropy,display_range:e,
  ordered:e1,reversed:e2,
  printed_lower_minus_ordered_upper:e[0]-e1.standard_relative_entropy_upper,
  required_mean_modal_accuracy_to_reach_printed_lower:(1+e[0])/2,
  ordinary_ordered_compatible:e[0]<=e1.standard_relative_entropy_upper,
  ordinary_reversed_compatible:e[0]<=e2.standard_relative_entropy_upper
 },
 tab1:{fads:mathTab1(t.tab1.fads),aging:mathTab1(t.tab1.aging)},
 information_criterion_controls:t.tab2.map(ic),
 pearson_controls:t.tab3_controls.map(x2)
};
console.log(JSON.stringify(out,null,2));
