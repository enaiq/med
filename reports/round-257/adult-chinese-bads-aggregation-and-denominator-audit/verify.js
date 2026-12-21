"use strict";
// Published group summaries only. Usage: node verify.js
const fs = require("node:fs"), path = require("node:path");
const I = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const e = I.rounding.outer_closed_half_unit;
const {sleep_disorder_n:N,volunteer_n:M,sample_median_split:S,domain_range:DR,total_range:TR} = I.study;
const A=S.at_least, B=S.stricter_below;
const round = x => +x.toFixed(9);
const pair = (l,h) => [round(l),round(h)];
function tRange(r,n,m,pooled){
  const [a,s,b,t,printed]=r,d=Math.abs(a-b);
  const se=(sa,sb)=>pooled ?
    Math.sqrt(((n-1)*sa**2+(m-1)*sb**2)/(n+m-2)*(1/n+1/m)) :
    Math.sqrt(sa**2/n+sb**2/m);
  const lo=Math.max(0,d-2*e)/se(s+e,t+e), hi=(d+2*e)/se(s-e,t-e);
  return {t:round(d/se(s,t)),range_with_display_rounding:pair(lo,hi),printed_t:printed,compatible:lo<=printed+e&&hi>=printed-e};
}
const T1=I.rows_table1.rows,T2=I.rows_table2.rows;
const t1=T1.map((r,i)=>({row:I.row_order_table1[i], ...tRange(r,N,M,false)}));
const t2=T2.map((r,i)=>({row:I.row_order_table2[i],welch_tRange_using_printed_n:tRange(r,A,B,false),pooled_tRange_using_printed_n:tRange(r,A,B,true),counterfactual_tRange_using_table1_n:tRange(r,N,M,false)}));
const [a,s,b,t]=T2[3];
const mu=(A*a+B*b)/(A+B);
const merged=(s,t,d)=>Math.sqrt(((A-1)*s**2+(B-1)*t**2 + A*B/(A+B)*d**2)/(A+B-1));
const maxBelow=Math.floor(N/2), t1six=T1[5], t1total=T1[6];
const sumFirst5=k=>round(T1.slice(0,5).reduce((q,r)=>q+r[k],0));
const results={
  median_split:{n:N,median_position_1_based:(N+1)/2,strictly_below_max:maxBelow,at_least_min:N-maxBelow,printed_counts:[A,B],excess_strictly_below:B-maxBelow},
  score_ranges:{printed_upper_limit_each_domain:DR[1],domain6_printed_mean:[t1six[0],t1six[2]],domain6_mean_rounding_lower_bounds:[round(t1six[0]-e),round(t1six[2]-e)],printed_total_upper_limit:TR[1],control_total_print:[t1total[2],t1total[3]],control_total_sd_rounding_lower_bound:round(t1total[3]-e),control_total_sample_sd_upper_if_same_unweighted_85_and_max_24:round(Math.sqrt(M)*Math.max(0,TR[1]-(t1total[2]-e)))},
  table1_display_pattern:{sum_first_five_domains_means_by_group:[sumFirst5(0),sumFirst5(2)],printed_sixth_domain_means_by_group:[t1six[0],t1six[2]],two_times_the_sixth_column_means:[round(2*t1six[0]),round(2*t1six[2])],printed_totals:[t1total[0],t1total[2]]},
  table2_recombined_groups_if_same_unweighted_score:{weight_sum:A+B,mean:round(mu),mean_possible_interval:pair(mu-e,mu+e),sample_sd:round(merged(s,t,Math.abs(a-b))),sd_possible_interval:pair(merged(s-e,t-e,Math.max(0,Math.abs(a-b)-2*e)),merged(s+e,t+e,Math.abs(a-b)+2*e))},
  independent_sample_t:{
    table1_rounding_compatibility:t1.filter(x=>x.compatible).length,table1_rows:t1,
    table2_rounding_compatibility:{with_printed_n_welch:t2.filter(x=>x.welch_tRange_using_printed_n.compatible).length,with_printed_n_pooled:t2.filter(x=>x.pooled_tRange_using_printed_n.compatible).length,counterfactual_with_table1_n:t2.filter(x=>x.counterfactual_tRange_using_table1_n.compatible).length},table2_rows:t2},
  publication_metadata:{pdf_authors:I.bibliographic.pdf_authors,html_authors:I.bibliographic.html_authors,pdf_title:I.bibliographic.pdf_title,html_title:I.bibliographic.html_title}
};
console.log(JSON.stringify(results,null,2));
