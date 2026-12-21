// Numerical replay of the formal paper's visible group summaries only.
const decimals=(x,k=11)=>Number(x.toPrecision(k));
const publishedRegions=[
 ["parietal-occipital",885],["frontal",613],["cerebellum",313],
 ["temporal",301],["basal_ganglia",287],["brainstem",173]
];
function matchingNumerator(rate,n,method){
 for(let k=0;k<=n;k++){
  if(method==="round_one_tenth_percent"){
    if((2*rate-1)*n<=2000*k&&2000*k<(2*rate+1)*n)return k;
  } else if(method==="truncate_one_tenth_percent"){
    if(rate*n<=1000*k&&1000*k<(rate+1)*n)return k;
  } else throw Error("unknown display convention");
 }
 return null;
}
function commonMinimum(method){
 for(let i=1;i<=1000;i++){
  const numerators=publishedRegions.map(([,r])=>matchingNumerator(r,i,method));
  if(numerators.every(x=>x!==null))return {denominator:i,numerators};
 }
 return null;
}
const methods=["round_one_tenth_percent","truncate_one_tenth_percent"];
const regional=Object.fromEntries(methods.map(method=>[method,{
 by_region:publishedRegions.map(([region,r])=>{
  let first=null;
  for(let n=1;n<=1000;n++){
    const k=matchingNumerator(r,n,method);
    if(k!==null){first={n,k};break;}
  }
  return {region,printed_percent:r/10,at_whole_patient_n_16:matchingNumerator(r,16,method),
    at_whole_lesion_n_73:matchingNumerator(r,73,method),first_single_rate_compatible_fraction:first};
 }),
 first_common_compatible_fraction_vector:commonMinimum(method)
}]));
// Integrate the standardized Student t density after u = sqrt(df) tan(theta).
function integrateCos(lo,hi,df){
 const n=4096,h=(hi-lo)/n, f=(x)=>Math.cos(x)**(df-1);
 let t=f(lo)+f(hi);
 for(let i=1;i<n;i++)t+=(i%2?4:2)*f(lo+i*h);
 return t*h/3;
}
function twoSided(t,df){
 const h=Math.PI/2;
 return integrateCos(Math.atan(Math.abs(t)/Math.sqrt(df)),h,df)/integrateCos(0,h,df);
}
const printed={initial_mean:1.036,initial_SD:.186,later_mean:.937,later_SD:.086,p:.005};
function compare(n,m,x,y,s,t){
 const vP=((n-1)*s*s+(m-1)*t*t)/(n+m-2),dfP=n+m-2;
 const tP=(x-y)/Math.sqrt(vP*(1/n+1/m));
 const A=s*s/n,B=t*t/m,dfW=(A+B)**2/(A*A/(n-1)+B*B/(m-1)),tW=(x-y)/Math.sqrt(A+B);
 return {first_n:n,second_n:m,pooled:{t:decimals(tP),df:dfP,P:decimals(twoSided(tP,dfP))},
  Welch:{t:decimals(tW),df:decimals(dfW),P:decimals(twoSided(tW,dfW))}};
}
const {initial_mean:a,initial_SD:x,later_mean:b,later_SD:y}=printed;
const scenarios={lesion_sizes:compare(73,32,a,b,x,y),patient_sizes:compare(16,11,a,b,x,y),
  equal_sizes_independent_11:compare(11,11,a,b,x,y)};
const n=11,df=n-1, rounding=.0005;
const tMax=(a-b+2*rounding)/(x-y-2*rounding)*Math.sqrt(n);
const paired={n,df,largest_possible_abs_t_given_rounding_allowing_correlation_1:decimals(tMax),
  smallest_possible_two_sided_P_under_same_patients_and_same_published_moments:decimals(twoSided(tMax,df))};
if(scenarios.lesion_sizes.pooled.P.toFixed(3)!=="0.005"||
   paired.smallest_possible_two_sided_P_under_same_patients_and_same_published_moments<=.0055||
   regional.round_one_tenth_percent.first_common_compatible_fraction_vector.denominator!==607||
   regional.truncate_one_tenth_percent.first_common_compatible_fraction_vector.denominator!==491||
   regional.round_one_tenth_percent.by_region[4].first_single_rate_compatible_fraction.n!==87)
 throw Error("Unexpected aggregate checks");
console.log(JSON.stringify({source:"10.3969/j.issn.1674-8034.2013.05.005",
 public_aggregate_layers:{initial_patients:16,followup_patients:11,initial_lesions:73,followup_lesions:32,age_years:[20,41]},
 published_location_percentages:regional,followup_ADC_units:"10^-3 mm^2/s",
 printed_ADC_summary:printed,conditional_independent_t:scenarios,conditional_paired_11_rounding_bound:paired},null,2));
