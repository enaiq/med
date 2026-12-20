"use strict";

const fs=require("node:fs");
const path=require("node:path");
const assert=require("node:assert/strict");

const sum=(xs)=>xs.reduce((a,b)=>a+b,0);
const rounded=(x)=>Number(x.toFixed(9));
function closestSums(n,m,maxInt) {
  const candidates=[];
  for(let s=0;s<=n*maxInt;s++) {
    if(2*Math.abs(100*s-m*n)<=n)candidates.push(s);
  }
  return candidates;
}
function countWindow(n,m) {
  return [n*(2*m-1)/200,n*(2*m+1)/200].map(rounded);
}
function independentT(n1,n2,d,s1,s2,mode) {
  const v1=s1*s1, v2=s2*s2;
  const se2=mode==="Welch"?v1/n1+v2/n2:((n1-1)*v1+(n2-1)*v2)/(n1+n2-2)*(1/n1+1/n2);
  return d/Math.sqrt(se2);
}
function pTwoSidedEvenDf(df,t) {
  // Simpson integration of the Student density on [0, |t|].
  assert(df>=2&&df%2===0);
  let c=1/(2*Math.sqrt(2));
  for(let d=2;d<df;d+=2)c*=((d+1)/d)*Math.sqrt(d/(d+2));
  const f=(x)=>c*(1+x*x/df)**(-(df+1)/2);
  const iters=4096, m=Math.abs(t), h=m/iters;
  let q=f(0)+f(m);
  for(let i=1;i<iters;i++)q+=(i%2?4:2)*f(i*h);
  return 1-2*(h/3)*q;
}
function run(raw){
 const a=raw.primary_study.table6, maxInt=raw.primary_study.sample_outcome_scale.score_support_integers[1];
 const checked=[];
 for(const [g,x] of Object.entries({intervention:a.intervention,comparison:a.comparison})){
   for(const time of ["baseline","month2"]){
     const m=x[time], n=x.n_printed;
     const compatible_denominators=[];
     for(let d=2;d<=n;d++){
       const candidates=closestSums(d,m.mean_hundredths,maxInt);
       if(candidates.length)compatible_denominators.push({n:d,candidate_sums:candidates});
     }
     checked.push({
       arm:g,time,n_printed:n,mean:m.mean_hundredths/100,sd:m.sd_hundredths/100,
       total_window_printed_n:countWindow(n,m.mean_hundredths),
       integer_sum_candidates_at_printed_n:closestSums(n,m.mean_hundredths,maxInt),
       compatible_effective_denominators:compatible_denominators
     });
   }
 }
 assert.equal(checked.length,4);
 assert(checked.every(r=>r.integer_sum_candidates_at_printed_n.length===0));
 const forTime=(g,t)=>checked.find(r=>r.arm===g&&r.time===t);
 const postA=forTime("intervention","month2"), postB=forTime("comparison","month2");
 const dMax=((a.intervention.month2.mean_hundredths-a.comparison.month2.mean_hundredths)+1)/100;
 const sAmin=(2*a.intervention.month2.sd_hundredths-1)/200;
 const sBmin=(2*a.comparison.month2.sd_hundredths-1)/200;
 const bounds={};
 for(const mode of ["Welch","pooled"]){
   let best={t:-1,n_intervention:0,n_comparison:0};
   for(const x of postA.compatible_effective_denominators){
     for(const y of postB.compatible_effective_denominators){
       const t=independentT(x.n,y.n,dMax,sAmin,sBmin,mode);
       if(t>best.t)best={t,n_intervention:x.n,n_comparison:y.n};
     }
   }
   bounds[mode]={...best,t:rounded(best.t)};
 }
 const full_n_positive_controls={};
 for(const time of ["baseline","month2"]){
  const A=forTime("intervention",time),B=forTime("comparison",time);
  const t=independentT(A.n_printed,B.n_printed,A.mean-B.mean,A.sd,B.sd,"pooled");
  const df=A.n_printed+B.n_printed-2;
  const p=pTwoSidedEvenDf(df,t);
  assert.equal(Number(t.toFixed(3)),a.printed_independent_t_and_p[time].t);
  assert.equal(Number(p.toFixed(3)),a.printed_independent_t_and_p[time].p);
  full_n_positive_controls[time]={df,t:rounded(t),p:rounded(p),printed:a.printed_independent_t_and_p[time]};
 }
 const tPrintLo=a.printed_independent_t_and_p.month2.t-0.0005;
 assert(bounds.Welch.t<tPrintLo&&bounds.pooled.t<tPrintLo);
 const sameBeforeAfter={};
 for(const arm of ["intervention","comparison"]){
   const d0=forTime(arm,"baseline").compatible_effective_denominators.map(x=>x.n);
   const d1=forTime(arm,"month2").compatible_effective_denominators.map(x=>x.n);
   sameBeforeAfter[arm]=d0.filter(n=>d1.includes(n));
 }
 return {
   table6_numerator_checks:checked,
   post_t_bounds:{n_pair_count:postA.compatible_effective_denominators.length*postB.compatible_effective_denominators.length,
    delta_mean_upper:dMax,sd_intervention_lower:sAmin,sd_comparison_lower:sBmin,bounds,printed_t_lower:rounded(tPrintLo)},
   possible_same_before_after_n_by_arm_from_means_only:sameBeforeAfter,
   full_n_positive_controls
 };
}
const raw=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
process.stdout.write(JSON.stringify(run(raw),null,2)+"\n");
