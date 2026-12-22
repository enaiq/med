"use strict";
const fs=require("node:fs"),path=require("node:path");
const q=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const n=q.completed_n,df=n-1;
function integrate(a,b,f) {
  const n=8192,h=(b-a)/n;let out=f(a)+f(b);
  for(let i=1;i<n;i++)out+=(i%2?4:2)*f(a+i*h);
  return out*h/3;
}
const shape=t=>Math.pow(Math.cos(t),df-1);
const base=integrate(0,Math.PI/2,shape);
const p=t=>integrate(Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2,shape)/base;
const test_rows=q.rows.map(a=>{
  const mid=Math.abs(Number(a.printed_t)),pp=Number(a.printed_p);
  const tRange=[Math.max(0,mid-.005),mid+.005], pRange=[p(tRange[1]),p(tRange[0])],
    publishedPRange=[Math.max(0,pp-.0005),pp+.0005];
  return {label:a.label,tRange,recomputed_p:p(mid),pRange,printed_p_range:publishedPRange,
    common_rounding: Math.max(pRange[0],publishedPRange[0])<=Math.min(pRange[1],publishedPRange[1])};
});
const L=q.strategy_agreement_limits_text, z=L.formula_coefficient;
const lo=Number(L.smaller),hi=Number(L.larger),h=0.5*10**(-L.rounding_dp);
const dMean=[(lo+hi-2*h)/2,(lo+hi+2*h)/2];
const dSd=[(hi-lo-2*h)/(2*z),(hi-lo+2*h)/(2*z)];
const tUpper=Math.max(...dMean.map(Math.abs))*Math.sqrt(n)/dSd[0];
console.log(JSON.stringify({
 n,df,test_rows,
 strategy_printed_text_conditions:{difference_mean_range:dMean,difference_sd_range:dSd,conservative_abs_t_upper:tUpper,
  p_min_under_abs_t_bound:p(tUpper),candidate_minus_point064_p:p(-.064)}
},null,2));
