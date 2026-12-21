"use strict";
// Recompute from publicly reported aggregates. Run: node verify.js
const fs=require("node:fs"), path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const J=I.ji, H=I.chan_later_hk;
const h=.5*10**(-J.f_eta_decimals), r=x=>+x.toFixed(9);
const eta=(f,d1,d2)=>f*d1/(f*d1+d2);
function compare(row,d1=row.d1){
  const {f,d2,partial_eta_squared:y}=row;
  const lo=eta(f-h,d1,d2), hi=eta(f+h,d1,d2);
  return {label:row.label,F:f,df:[d1,d2],print:y,expected:r(eta(f,d1,d2)),expected_rounding_interval:[r(lo),r(hi)],compatible_with_both_display_intervals:lo<=y+h&&hi>=y-h};
}
function pgr(d,n,m){
  // m is tenths of a percentage point (90.7% -> m=907).
  return 2000*d >= (2*m-1)*n && 2000*d < (2*m+1)*n;
}
const N=H.assessed, candidates={by_total:{}};
for(let a=1;a<N;++a)for(let b=1;b<=N-a;++b){
  let x=0,y=0;
  for(let u=0;u<=a;++u)if(pgr(u,a,H.printed_recall_percentage_tenths))++x;
  for(let w=0;w<=b;++w)if(pgr(w,b,H.printed_specificity_percentage_tenths))++y;
  if(x*y)candidates.by_total[a+b]=(candidates.by_total[a+b]||0)+x*y;
}
const max=Math.max(...Object.keys(candidates.by_total).map(Number));
const rows=J.comparison_rows.map(row=>compare(row));
const g=J.negative_rounding_comparison;
const res={
  ji:{group_n:J.group_n,group_n_sum:J.group_n.reduce((a,b)=>a+b,0),n_time_levels:J.n_time_levels,
    time_as_printed:compare(J.time_row),time_one_dimensional_candidate:compare(J.time_row,J.n_time_levels-1),
    six_same_field_positive_controls:{compatible:rows.filter(row=>row.compatible_with_both_display_intervals).length,n:rows.length,rows},
    group_rounding_control:{...compare(g),exact_central_3_decimals_truncation:Math.floor(1000*eta(g.f,g.d1,g.d2))/1000}},
  hk_conditional_integer_check:{assessed:N,printed_rate_percent:[H.printed_recall_percentage_tenths/10,H.printed_specificity_percentage_tenths/10],full_141_candidate_count:candidates.by_total[N]||0,largest_possible_complete_subset:max,largest_subset_candidate_count:candidates.by_total[max],other_analysis_totals_compatible_under_assumptions:candidates.by_total}
};
console.log(JSON.stringify(res,null,2));
