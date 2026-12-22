const ratio=(n,d)=>({n,d,percent:+(100*n/d).toFixed(8),display:(100*n/d).toFixed(1)});
const ix=129,dx=119,total=ix+dx;
const pearson=(a,b,n,m)=>(n+m)*(a*(m-b)-b*(n-a))**2/(n*m*(a+b)*(n+m-a-b));
function erfc(x){
  let term=x,sum=term;
  for(let n=1;n<100;n++){
    term *= -x*x/n;
    const a=term/(2*n+1);
    sum+=a;
    if(Math.abs(a)<1e-18) break;
  }
  return 1-2*sum/Math.sqrt(Math.PI);
}
const x=pearson(66,82,ix,dx);
const ans={
 published_group_totals:{independent:ix,dependent:dx,all:total},
 table1_pulmonary_infection_at_baseline:{
   printed_dependent_count:23, printed_dependent_percent:9.3,
   dependent_using_group_denominator:ratio(23,dx),
   dependent_using_whole_table_denominator:ratio(23,total),
   independent_using_group_denominator:ratio(13,ix),
   aggregate_using_whole_table_denominator:ratio(13+23,total),
   group_based_dependent_minus_independent_pp:+(100*(23/dx-13/ix)).toFixed(8)
 },
 table2_baseline_sadq_h_or_and_interval:{
   odds_ratio:1.08,ci_printed:[0.9,1.05],point_minus_upper_printed:0.03,
   point_rounding_lower_bound:1.075,upper_rounding_upper_bound:1.055,
   gap_between_rounding_bounds:0.02
 },
 aphasia_at_baseline_controls:{
   amongst_all_enrolled:ratio(160,270),
   amongst_three_month_completers:ratio(66+82,total),
   independent:ratio(66,ix),dependent:ratio(82,dx),
   pearson_chi_squared:+x.toFixed(9),df:1,pearson_two_sided_p:+erfc(Math.sqrt(x/2)).toFixed(9)
 }
};
console.log(JSON.stringify(ans,null,2));
