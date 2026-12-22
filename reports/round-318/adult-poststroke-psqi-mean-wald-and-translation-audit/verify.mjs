// Run: node verify.mjs. Published group summaries only.
const n=123, psqi_total_groups=[34,89], abstract_mean=12.32, table_mean=12.49, sd=2.45;
const beta=.728,se=.44,w=2.735,p=.048,or=2.071,ci=[1.874,2.908], z=1.959963984540054;
const loB=beta-.0005,hiB=beta+.0005,loS=se-.005,hiS=se+.005;
const f=(x,d=6)=>Number(x.toFixed(d));
const interval=(x,d)=>[f(x-.5*10**(-d)),f(x+.5*10**(-d))];
const odds=(a,b,k)=>Math.exp(a+k*z*b);
function erf(x){
 let factor=x,total=x;
 for(let k=1;k<60;k++){factor*=-x*x/k;total+=factor/(2*k+1);}
 return 2*total/Math.sqrt(Math.PI);
}
const p1=(w)=>1-erf(Math.sqrt(w/2)); // chi-square df1 gives two-sided Wald p
const loMean=interval(abstract_mean,2),hiMean=interval(table_mean,2);
console.log(JSON.stringify({
 n,psqi_total_groups,psqi_total_group_sum:psqi_total_groups.reduce((s,x)=>s+x,0),
 psqi_total:{abstract_mean,table_mean,shared_printed_sd:sd,
  printed_difference:f(table_mean-abstract_mean),mean_rounding_intervals:[loMean,hiMean],
  gap_between_rounding_intervals:f(hiMean[0]-loMean[1])},
 payment_wald:{
   published:{beta,se,wald:w,p,or,ci},ordinary_one_df_p_from_wald:f(p1(w),8),
   ordinary_p_allow_printed_wald_rounding:[p1(w+.0005),p1(w-.0005)].map(x=>f(x,8)),
   ordinary_w_from_beta_se:f((beta/se)**2),ordinary_w_allow_beta_and_se_rounding:[f((loB/hiS)**2),f((hiB/loS)**2)],
   exp_beta:f(Math.exp(beta)),ordinary_CI:[f(odds(beta,se,-1)),f(odds(beta,se,1))],
   ordinary_CI_lower_end_range:[f(odds(loB,hiS,-1)),f(odds(hiB,loS,-1))],
   ordinary_CI_upper_end_range:[f(odds(loB,loS,1)),f(odds(hiB,hiS,1))]},
 bilingual:{OR_depression:1.483,depression_chinese_table5:[1.204,1.826],
   depression_english:[1.081,1.869],body_image_chinese_table5:[1.081,1.869]},
},null,2));
