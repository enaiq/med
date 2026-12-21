const pct=(k,n,d=4)=>Number((100*k/n).toFixed(d));
const rankCategory=(n,r)=>{let sum=0;for(let i=0;i<n.length;i++){sum+=n[i];if(r<=sum)return i;}throw new Error("rank outside table");};
const bounds=(counts,scale,ranks)=>[scale[rankCategory(counts,ranks[0])][0],scale[rankCategory(counts,ranks[1])][1]];
const cases=[
 {domain:"depression",n:[19,13,22,21,11],q:[7,28],classification:[[0,9],[10,13],[14,20],[21,27],[28,null]]},
 {domain:"anxiety",n:[3,18,34,16,15],q:[7,27],classification:[[0,7],[8,9],[10,14],[15,19],[20,null]]},
 {domain:"stress",n:[9,47,22,8,0],q:[7,28],classification:[[0,14],[15,18],[19,25],[26,33],[34,null]]}
];
const ranks={q1:[21,23],q3:[64,66]};
const intervals=cases.map(({domain,n,q,classification})=>{
 const q1=bounds(n,classification,ranks.q1),q3=bounds(n,classification,ranks.q3);
 return {domain,counts:n,n:n.reduce((a,b)=>a+b,0),published_iqr:q,q1_bound:q1,q3_bound:q3, lower_endpoint_below_min:q1[0]-q[0],upper_endpoint_above_max:q[1]-q3[1]};
});
const out={
 xuanwu_abstract:{age_range:[17,71],whole:118,subset:87,printed_pairs:[[31,118,24.6],[58,87,66.0],[78,87,89.7]],
 ratios_percent:[pct(31,118),pct(58,87),pct(78,87)],
 ratios_one_decimal:[pct(31,118,1),pct(58,87,1),pct(78,87,1)]},
 vienna_table1:{
  roster:[86,59,27], employment_row_print_n:[27,27,10], employment_subgroups_sum:27+10,
  employment_print_percent:[31.4,45.8,30.7], employment_given_heads_one_decimal:[pct(27,86,1),pct(27,59,1),pct(10,27,1)],
  diagnosis_over_3_months_print_n:[57,40,17], diagnosis_over_3_months_print_percent:[66.3,66.3,63.0],
  diagnosis_over_3_months_given_heads_one_decimal:[pct(57,86,1),pct(40,59,1),pct(17,27,1)]
 },
 vienna_table6:{ranks,intervals}
};
if(intervals.some(x=>x.n!==86||x.lower_endpoint_below_min<=0||x.upper_endpoint_above_max<=0)
   || out.xuanwu_abstract.ratios_one_decimal.join()!=="26.3,66.7,89.7"
   || out.vienna_table1.diagnosis_over_3_months_given_heads_one_decimal.join()!=="66.3,67.8,63")throw new Error("publication-field cross-check failed");
console.log(JSON.stringify(out,null,2));
