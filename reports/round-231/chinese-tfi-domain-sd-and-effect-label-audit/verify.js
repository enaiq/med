#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {taiwan:x,mainland:y}=a;
const [n0,n1]=x.n,N=x.N;
const num=Number, f=(v,d=8)=>Number(v.toFixed(d)), bound=(a,du)=>[Number(a)-du,Number(a)+du];
const range=a=>[Math.min(...a),Math.max(...a)];
const intersects=(a,b)=>Math.max(a[0],b[0])<=Math.min(a[1],b[1]);
const cart=arr=>arr.reduce((old,row)=>old.flatMap(a=>row.map(b=>a.concat(b))),[[]]);
const compute=([m0,s0,m1,s1])=>({
  tPooled:(m0-m1)/Math.sqrt((((n0-1)*s0*s0+(n1-1)*s1*s1)/(N-2))*(1/n0+1/n1)),
  tWelch:(m0-m1)/Math.sqrt(s0*s0/n0+s1*s1/n1),
  pooledMean:(n0*m0+n1*m1)/N,
  combinedSD:Math.sqrt(((n0-1)*s0*s0+(n1-1)*s1*s1+n0*n1/N*(m0-m1)*(m0-m1))/(N-1))
});
function calc(r){
 const inVals=r.group0.concat(r.group1).map(num), center=compute(inVals);
 const all=cart(inVals.map(z=>bound(z,.005))).map(compute);
 return {center:Object.fromEntries(Object.entries(center).map(([k,v])=>[k,f(v)])),ranges:Object.fromEntries(Object.keys(center).map(k=>[k,range(all.map(a=>a[k])).map(v=>f(v))]))};
}
const psych=calc(x.table6.psychological),kcl=calc(x.table6.KCL);
const m=Number(x.table6.psychological.group0[0])+.005;
const cap=f(Math.sqrt(n0/(n0-1)*m*(x.psychological_range[1]-m)));
const total=Object.entries(x.table6).filter(([l])=>l!=="KCL").map(([,r])=>(n0*num(r.group0[0])+n1*num(r.group1[0]))/N).reduce((a,b)=>a+b,0);
const rmsea=(c,n)=>Math.sqrt(Math.max(0,(c-x.table4.df)/(x.table4.df*n)));
const chi=num(x.table4.chi2), rm=rmsea(chi,N-1), rm2=rmsea(chi,N);
const pathCoef=Object.fromEntries(Object.entries(y.table4_path_coefficients).map(([k,v])=>[k,num(v)]));
const ind=[pathCoef.pain_to_depression*pathCoef.depression_to_cognition,pathCoef.pain_to_frailty*pathCoef.frailty_to_cognition,pathCoef.pain_to_depression*pathCoef.depression_to_frailty*pathCoef.frailty_to_cognition];
const sumT=ind.reduce((a,b)=>a+b,0), printed=y.table5_rows.slice(3).map(v=>num(v.estimate)), printedSum=printed.reduce((a,b)=>a+b,0);
const o={
 taiwan:{
   n:x.n,total_n:N,score_support:x.psychological_range,
   psychological:{lower_scoring_group_max_SD_from_mean_cap:cap,lower_group_printed_SD_rounding:bound(x.table6.psychological.group0[1],.005).map(z=>f(z)),published_t:x.table6.psychological.t,cross_group:psych,table1_printed_psychological_SD:x.table1.psychological[1],table1_printed_psychological_mean:x.table1.psychological[0]},
   positive_control:{KCL_printed_t:x.table6.KCL.t,KCL_welch_rounding:kcl.ranges.tWelch,three_domain_weighted_total_mean:f(total),total_mean_as_printed:x.table1.total[0]},
   same_model_ordinary_RMSEA:{printed:x.table4.rmsea,chi2:x.table4.chi2,df:x.table4.df,N,N_minus_one: f(rm),N_denominator:f(rm2),N_minus_one_chi2_rounding:bound(chi,.05).map(v=>f(rmsea(v,N-1))),both_NFI_labels:x.table4.nfi}
 },
 mainland:{
   n:y.N,table5_printed_label:y.table5_label,negative_points:y.table5_rows.filter(v=>num(v.estimate)<0).length,negative_CI_endpoints:y.table5_rows.flatMap(r=>r.CI).filter(v=>num(v)<0).length,rounded_path_products:ind.map(x=>f(x,3)),path_products:ind.map(x=>f(x)),total_indirect_center_from_paths:f(sumT),paper_indirect_sum:f(printedSum),paper_direct_plus_indirect:f(printedSum+pathCoef.pain_direct)
 }
};
assert.equal(n0+n1,N);
assert(cap<o.taiwan.psychological.lower_group_printed_SD_rounding[0]);
assert(!intersects(bound(x.table6.psychological.t,.005),psych.ranges.tPooled)&&!intersects(bound(x.table6.psychological.t,.005),psych.ranges.tWelch));
assert(!intersects(bound(x.table1.psychological[1],.005),psych.ranges.combinedSD));
assert(intersects(bound(x.table1.psychological[0],.005),psych.ranges.pooledMean));
assert(intersects(bound(x.table6.KCL.t,.005),kcl.ranges.tWelch));
assert(Math.abs(total-num(x.table1.total[0]))<.005);
assert(!intersects(bound(x.table4.rmsea,.00005),o.taiwan.same_model_ordinary_RMSEA.N_minus_one_chi2_rounding));
assert.deepEqual(o.mainland.rounded_path_products,printed);
assert.equal(o.mainland.negative_points,6);
assert.equal(o.mainland.negative_CI_endpoints,12);
assert.equal(o.mainland.paper_direct_plus_indirect,num(y.table5_rows[0].estimate));
console.log(JSON.stringify(o,null,2));
