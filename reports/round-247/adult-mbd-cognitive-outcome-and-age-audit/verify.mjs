// R247: published group-level four cells and bounded variance.
function erf(x){
 let t=x,sum=x;
 for(let i=1;i<120;i++){
  t*=-x*x/i;
  const v=t/(2*i+1);
  sum+=v;
  if(Math.abs(v)<1e-17)break;
 }
 return 2/Math.sqrt(Math.PI)*sum;
}
const chp=(x)=>1-erf(Math.sqrt(x/2));
const choose=(n,k)=>{if(k<0||k>n)return 0;let a=1;for(let i=1;i<=Math.min(k,n-k);i++)a=a*(n-i+1)/i;return a;};
function cells(n,m,a,b){
 const N=n+m,T=a+b,delta=a*m-b*n;
 const D=n*m*T*(N-T);
 if(!D)return null;
 const chi=N*delta**2/D;
 const Yates=N*Math.max(0,Math.abs(delta)-N/2)**2/D;
 const prob=k=>choose(n,k)*choose(m,T-k)/choose(N,T);
 const observed=prob(a); let p=0;
 for(let i=Math.max(0,T-m);i<=Math.min(n,T);i++){
  const u=prob(i);
  if(u<=observed+1e-13)p+=u;
 }
 return {count:[a,b],group_n:[n,m],chi_square:chi,pearson_p:chp(chi),yates_p:chp(Yates),fisher_two_sided:p};
}
const p3=x=>x.toFixed(3);
const raw=cells(5,16,1,2),matches=[];
for(let k=0;k<=16;k++){const x=cells(5,16,1,k);if(x&&p3(x.pearson_p)==='0.027')matches.push(k);}
const sampleBound=(n,a,b,m)=>Math.sqrt(n/(n-1)*(m-a)*(b-m));
const paddedBound=(n,a,b,lo,hi)=>{
 const m=Math.max(lo,Math.min(hi,(a+b)/2));return sampleBound(n,a,b,m);
};
const out={
 chongqing:{
  cognitive_discharge_table:raw,cognitive_one_year_table:cells(5,15,1,11),
  cognitive_total_other_section:13,favorable_candidate_after_holding_poor_n1_and_total_13:12,
  preserving_poor_n1_and_matching_discharge_p_0_027_candidates_for_favorable_n:matches,
  reconstructed_conditionally_from_total_13:cells(5,16,1,12),
  positive_controls:{altered_consciousness:cells(5,16,5,8),pyramidal_signs:cells(5,16,4,3),discharge_good_pct:16/21*100,one_year_good_pct:15/20*100,neighbor_7_pct:7/21*100},
  anemia_lab_paragraph:{published_count:4,published_pct:4.8,overall_n:21,overall_candidate_pct:4/21*100}
 },
 shenyang_age:{
  n:9,bounds_printed:[37,62],mean_printed:47,dispersion_printed:14.5,
  bound_as_sample_sd:sampleBound(9,37,62,47),
  outer_bound_as_sample_sd:paddedBound(9,36.5,62.5,46.995,47.005),
  rounded_printed_sd_min:14.495,favorable_fraction:5/9
 }
};
if(matches.join()!=='12'||p3(raw.pearson_p)!=='0.676'||p3(out.chongqing.cognitive_one_year_table.fisher_two_sided)!=='0.109'||p3(out.chongqing.positive_controls.altered_consciousness.pearson_p)!=='0.044'||p3(out.chongqing.positive_controls.pyramidal_signs.pearson_p)!=='0.011'||out.shenyang_age.outer_bound_as_sample_sd>=out.shenyang_age.rounded_printed_sd_min)throw Error('check');
console.log(JSON.stringify(out,null,2));
