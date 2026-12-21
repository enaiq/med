// R218. All inputs are published study-level counts or clinical cohort marginals.
// node verify.mjs | cmp - results.json
"use strict";
const z95=1.959963984540054;
const rows=[
 ["Antolini",81,113,11.2],["Plotzker",11,11,8.5],
 ["Bravo",4,5,6.4],["Coulette",5,28,10.2],["Martinez-Jimenez",6,7,7.4],
 ["Martucci",5,10,8.3],["Piazza",9,10,8.3],["Regenhardt",28,48,10.7],
 ["Ronsin",4,5,6.4],["Salvarani",5,10,8.3],["Schaumberg",6,7,7.4],["Zhong",3,6,6.9]
];
const round=(x,k=9)=>Number(x.toFixed(k));
const sum=(arr,func)=>arr.reduce((a,x)=>a+func(x),0);
function dl(input,method){
 const r=input.map(([label,k,n,print])=>{
   const y=method==="simple"?Math.asin(Math.sqrt(k/n)):
     (Math.asin(Math.sqrt(k/(n+1)))+Math.asin(Math.sqrt((k+1)/(n+1))))/2;
   const v=1/(4*n+(method==="simple"?0:2));
   return {label,n,k,print,y,v,wi:1/v};
 });
 const Sw=sum(r,x=>x.wi), fixed=sum(r,x=>x.y*x.wi)/Sw,
      Q=sum(r,x=>x.wi*(x.y-fixed)**2),
      df=r.length-1, c=Sw-sum(r,x=>x.wi*x.wi)/Sw;
 const tau2=Math.max((Q-df)/c,0);
 const R=r.map(x=>({...x,re:1/(x.v+tau2)}));
 const W=sum(R,x=>x.re), Y=sum(R,x=>x.re*x.y)/W, se=1/Math.sqrt(W);
 const inverse=x=>Math.sin(Math.min(Math.PI/2,Math.max(0,x)))**2;
 return {
  count:sum(r,x=>x.k), total:sum(r,x=>x.n), study_count:r.length,
  q:round(Q),df,tau2:round(tau2),i2_pct:round(100*Math.max(0,(Q-df)/Q)),
  sin_sq_display_with_standard_normal_interval:[Y,Y-z95*se,Y+z95*se].map(x=>round(inverse(x))),
  weights:R.map(x=>({study_as_printed:x.label,computed_pct:round(100*x.re/W),printed_pct:x.print})),
  exact_to_one_decimal_weight_matches:R.filter(x=>Math.round(1000*x.re/W)===Math.round(10*x.print)).length
 };
}
function tail(z){
 const x=Math.abs(z)/Math.SQRT2;
 let term=x, sum=term;
 for(let k=1;k<80;k++){term*=-x*x/k;sum+=term/(2*k+1);}
 return 1-2/Math.sqrt(Math.PI)*sum;
}
const centres=[(.0+.068)/2,(.0675-.005)/2,(.0685+.005)/2];
const betaInterval=[.00335,.00345],
 seInterval=[(.0675-.005)/(2*z95),(.0685+.005)/(2*z95)];
const s=dl(rows,"simple"), d=dl(rows,"half-freeman-tukey");
const fraction=(k,n)=>round(100*k/n);
const compat=(n,p)=>Array.from({length:n+1},(_,k)=>k).filter(k=>Math.round(1000*k/n)===Math.round(10*p));
const out={
 print_fields:{
  meta_enrollment_studies:21, reported_enrollment:378, symptom_endpoint_rows:rows.length, cognitive_decline_printed_pct:70,
  meta_printed_symptom_ci_pct:[54,84], cognitive_q_printed:59.79,cognitive_tau2_printed:.0620,
  model_age_beta_printed:.0034,model_age_ci_printed:[.00,.068],model_age_p_printed:.05
 },
 cognitive_endpoint:{
  inputs:rows, observed_crude_pct:fraction(s.count,s.total),
  simple_arcsine_dl:s,
  half_freeman_tukey_dl_sensitivity:d
 },
 regression_wald_condition:{
  midpoint_from_printed_centres:round(centres[0]),
  rounded_beta_range:betaInterval,
  rounded_ci_midpoint_range:centres.slice(1).map(x=>round(x)),
  rounded_ci_implied_model_se_range:seInterval.map(x=>round(x)),
  p_range_from_beta_and_ci_width:[
    tail(betaInterval[1]/seInterval[0]),tail(betaInterval[0]/seInterval[1])].map(x=>round(x))
 },
 clinical_adult_positive_checks:{
  adult_age_bounds:[42,81], cohort_n:13, initial_onset_subgroups_expected:[3,7,3],
  initial_onset_subgroup_pct:[3,7,3].map(k=>fraction(k,13)), cognitive_symptom_pct:fraction(8,13),
  discharge_percentages_printed:[71.4,33.3], discharge_group_n:[7,6],
  discharge_ordinary_integer_numerators:[compat(7,71.4),compat(6,33.3)]
 }
};
if(s.count!==167||s.total!==260||s.exact_to_one_decimal_weight_matches!==12||
 Math.round(s.q*100)!==5979||Math.round(s.tau2*1e4)!==620||
 s.sin_sq_display_with_standard_normal_interval.map(x=>Math.round(100*x)).join()!=="70,54,84"||
 centres[1]<=betaInterval[1]||JSON.stringify(out.clinical_adult_positive_checks.discharge_ordinary_integer_numerators)!=="[[5],[2]]")
 throw Error("unexpected aggregate statistic");
console.log(JSON.stringify(out,null,2));
