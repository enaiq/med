"use strict";
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {completed_n:n,recurrent_fall_n:pos,other_n:neg} = x.enrollment;
if (pos+neg !== n) throw Error("Cohort groups differ from reported total");
// Units: 0.001 of a proportion. Both endpoints are conservatively accepted.
const hits = (a,b,z) => {const k=[]; for(let j=0;j<=b;j++) if((2*a-1)*b<=2000*j && 2000*j<=(2*a+1)*b) k.push(j); return k;};
const accuracy = x.table4.models.map(row=>{
  const candidate_pos_correct=hits(row.sensitivity_dp3,pos);
  const candidate_other_correct=hits(row.specificity_dp3,neg);
  return {model:row.model,candidate_pos_correct,candidate_other_correct,
    accuracy_pct: candidate_pos_correct.flatMap(a=>candidate_other_correct.map(b=>100*(a+b)/n)),
    printed_accuracy_pct:row.accuracy_pct_dp1/10};
});
// chi-square upper tail for df 1,3,4; erfc via composite Simpson integration.
function erfc(z) {
  const N=8192, h=(10-z)/N;
  const f=t=>Math.exp(-t*t);
  let s=f(z)+f(10);
  for(let j=1;j<N;j++) s+=(j%2===1?4:2)*f(z+j*h);
  return 2*s*h/(3*Math.sqrt(Math.PI));
}
function chiTail(df,c) {
  const t=c/2, u=Math.sqrt(t);
  if(df===1) return erfc(u);
  if(df===3) return erfc(u)+2*u*Math.exp(-t)/Math.sqrt(Math.PI);
  if(df===4) return (1+t)*Math.exp(-t);
  throw Error("df outside 1,3,4");
}
const nested=x.table4.likelihood_ratio.map(a=>{
  const m=x.table4.models.find(r=>r.model===a.smaller), k=x.table4.models.find(r=>r.model===a.larger);
  const diff=m.neg2loglik_dp3-k.neg2loglik_dp3;
  const df=k.reported_df-m.reported_df;
  return {comparison:[m.model,k.model],recomputed_deviance_difference:diff/1000,
   recomputed_diff_range_with_print_rounding:[(diff-1)/1000,(diff+1)/1000],
   printed_lr_difference:a.diff_dp3/1000,df_difference:df,
   ordinary_chi_square_p:chiTail(df,diff/1000),printed_p:a.p_display};
});
console.log(JSON.stringify({accuracy,model3_prose_accuracy_pct:x.model3_prose.accuracy_pct_dp1/10,nested},null,2));
