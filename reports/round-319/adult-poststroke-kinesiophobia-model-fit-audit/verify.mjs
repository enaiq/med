// Run: node verify.mjs. Uses only reported aggregate publication values.
const N=260,k=5,r2=.8550,adj_p=.858,printed_ratio=2.253,published_rmsea=.043;
const strokeCounts=[138,122];
const rounded=(x,n=8)=>Number(x.toFixed(n));
const adjust=r=>1-(1-r)*(N-1)/(N-k-1);
const unadjust=a=>1-(1-a)*(N-k-1)/(N-1);
const conventional_rmsea=q=>Math.sqrt(Math.max(0,(q-1)/(N-1)));
console.log(JSON.stringify({
 N,k,stroke_counts:strokeCounts,stroke_count_sum:strokeCounts.reduce((a,b)=>a+b,0),
 regression:{
  text_variance_share:r2,printed_adjusted_r2:adj_p,
  ordinary_adjusted_from_text:rounded(adjust(r2)),
  ordinary_adjusted_range_from_text_rounding:[rounded(adjust(.85495)),rounded(adjust(.85505))],
  printed_adjusted_rounding_interval:[.8575,.8585],
  ordinary_unadjusted_at_printed_adjusted:rounded(unadjust(adj_p))
 },
 sem:{
  printed_chi_square_over_df:printed_ratio,printed_rmsea:published_rmsea,
  ordinary_unscaled_rmsea_if_N260:rounded(conventional_rmsea(printed_ratio)),
  ordinary_rmsea_range_from_chi_square_per_df_rounding:[rounded(conventional_rmsea(2.2525)),rounded(conventional_rmsea(2.2535))],
  printed_rmsea_rounding_interval:[.0425,.0435]
 }
},null,2));
