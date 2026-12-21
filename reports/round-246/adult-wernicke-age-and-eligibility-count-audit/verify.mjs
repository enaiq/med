// R246 - group-level counts, standard rank positions, and integer rounding.
const n=17;
const toFixedRate=(k,d,p)=>Math.floor((2*100*10**p*k+d)/(2*d))/10**p;
const pct=(k,d)=>k/d*100;
const vals=(low,high)=>Array.from({length:high-low+1},(_,i)=>low+i);
const groups=[1,7,4,5];
const atRank=i=>i===1?[23,30]:i<=8?[31,50]:i<=12?[51,65]:[66,80];
const commonFirstQuartileRanks=[4,5,6];
const printedMRI=[[6,50,0],[4,33.3,1],[1,8.3,1],[2,16.7,1],[1,8.3,1],[1,8.3,1],[1,8.3,1]];
const y={
 male:{
   printed_text_pct:50,table_count:8,exact_pct:pct(8,n),table_precision:toFixedRate(8,n,1),
   counts_compatible_with_50_at_integer_pct:vals(0,n).filter(k=>toFixedRate(k,n,0)===50),
   nearest_small_counts_as_integer_pct:[toFixedRate(8,n,0),toFixedRate(9,n,0)]
 },
 age:{
   age_bin_count_sum:groups.reduce((a,b)=>a+b,0),
   common_lower_quartile_rank_intervals:commonFirstQuartileRanks.map(atRank),
   type7_q1_position:1+(n-1)/4, exact_odd_n_median_rank:(n+1)/2,
   median_rank_interval:atRank((n+1)/2),
   integer_age_candidates_for_printed_median_52_18:vals(51,65).filter(k=>k.toFixed(2)==='52.18'),
   integer_age_sum_candidates_for_printed_mean_52_18:vals(23*n,80*n).filter(k=>(k/n).toFixed(2)==='52.18'),
   candidate_mean_887_over_17:887/17
 },
 aggregate_feature_counts:{eye:5,gait:1,cerebellar:0,mental:17,n},
 mri:{
   examined:13,positive_printed:13,typical:7,other_printed:5,subtotal:7+5,
   displayed_row_denominator_candidates:printedMRI.map(([count,print,digits])=>vals(count,13).filter(d=>toFixedRate(count,d,digits)===print)),
   discussion_7_over_13_integer_pct:toFixedRate(7,13,0)
 },
 controls:{closed_enrollment:19-2,full_resolution:toFixedRate(14,n,1),residual:toFixedRate(3,n,1)}
};
if(y.male.counts_compatible_with_50_at_integer_pct.length||y.age.integer_age_candidates_for_printed_median_52_18.length||y.age.integer_age_sum_candidates_for_printed_mean_52_18.join()!=='887'||y.mri.displayed_row_denominator_candidates.some(a=>a.join()!=='12')||y.mri.discussion_7_over_13_integer_pct!==54)throw Error('check');
console.log(JSON.stringify(y,null,2));
