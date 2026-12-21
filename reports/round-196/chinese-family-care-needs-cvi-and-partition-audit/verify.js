"use strict";
const fs=require("node:fs");
const path=require("node:path");
const {demographics:d,cvi:c,positive:p}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const n1=d.group_efa_n, n2=d.group_cfa_n, N=n1+n2;
const h=.5*10**(-d.age_subgroup_digits);
const w=n1*n2/N, delta=Math.abs(d.cfa_age_mean-d.efa_age_mean);
function pool(sd1,sd2,difference,inputAdjustment=1,outputAdjustment=1) {
  return Math.sqrt(((n1-inputAdjustment)*sd1**2+(n2-inputAdjustment)*sd2**2+w*difference**2)/(N-outputAdjustment));
}
function integersForTenthPercent(rate,n) {
  const a=Math.round(10*rate), out=[];
  for(let k=0;k<=n;k++)if((2*a-1)*n<=2000*k&&2000*k<(2*a+1)*n)out.push(k);
  return out;
}
const age={center_mean:(n1*d.efa_age_mean+n2*d.cfa_age_mean)/N,center_sample_sd:pool(d.efa_age_sd,d.cfa_age_sd,delta),sample_sd_conservative_range:[pool(d.efa_age_sd-h,d.cfa_age_sd-h,Math.max(0,delta-2*h)),pool(d.efa_age_sd+h,d.cfa_age_sd+h,delta+2*h)],total_printed_sd_window:[d.total_age_sd-h,d.total_age_sd+h],mixed_subgroup_sample_total_population_center:pool(d.efa_age_sd,d.cfa_age_sd,delta,1,0)};
const pct={n:n2,printed:d.cfa_married_and_cohabiting_pct,integer_candidates:integersForTenthPercent(d.cfa_married_and_cohabiting_pct,n2),nearby:[369/n2*100,370/n2*100],one_fewer_records_candidates:integersForTenthPercent(d.cfa_married_and_cohabiting_pct,n2-1)};
const result={cvi:{first_round_printed_max_divided_by_printed_scale_average:c.first_i_cvi_retained_max/c.first_s_cvi_ave,first_round_retained_min_from_votes:17/c.first_experts,second_round_min_from_votes:16/c.second_experts},demographics_age:age,demographics_percent:pct,controls:{eligible_count:p.initial_n-p.withdrawal_n-p.incomplete_questionnaire_n,efa_cfa_sum:N,cfa_ordinary_rmsea:Math.sqrt((p.cfa_chi_square_to_df-1)/(n2-1)),efa_ordinary_count_candidates:p.efa_percentages.map(q=>integersForTenthPercent(q,n1)),cfa_neighboring_ordinary_count_candidates:p.cfa_percentages.map(q=>integersForTenthPercent(q,n2))}};
console.log(JSON.stringify(result,null,2));
