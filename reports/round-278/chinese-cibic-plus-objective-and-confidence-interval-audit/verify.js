"use strict";
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const {published_trial:t}=JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const clean=x=>Number(x.toFixed(12));
const w=(x,d)=>[clean(x-.5*10**(-d)),clean(x+.5*10**(-d))];
function check(o) {
 const {difference,ci95,p,precisions}=o;
 const diff=w(difference,precisions.difference), l=w(ci95[0],precisions.ci), u=w(ci95[1],precisions.ci), pr=w(p,precisions.p);
 const middle=[clean((l[0]+u[0])/2),clean((l[1]+u[1])/2)];
 const gap=clean(Math.max(0,middle[0]-diff[1],diff[0]-middle[1]));
 return {difference_rounding_window:diff,lower_endpoint_rounding_window:l,upper_endpoint_rounding_window:u,p_rounding_window:pr,interval_midpoint_rounding_window:middle,midpoint_min_gap:gap,every_ci_strictly_crosses_zero:l[1]<0&&u[0]>0,every_p_below_point_05:pr[1]<.05};
}
console.log(JSON.stringify({arms_sum:t.n_arms.reduce((a,b)=>a+b,0),cibic_plus:check(t.cibic_plus),sib_check:check(t.sib)},null,2));
