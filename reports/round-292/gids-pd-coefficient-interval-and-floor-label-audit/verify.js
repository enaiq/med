/* Check reported group-level B/CI and floor percentages; no raw observations. */
"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const r=(q,d=8)=>+q.toFixed(d);
const h=.005;
const zz=x.original.printed.map(({field,b,ci95,p})=>{
 const midpoint=(ci95[0]+ci95[1])/2, wB=[r(b-h),r(b+h)], wMid=[r(midpoint-h),r(midpoint+h)];
 return {field,b,ci95,p,display_midpoint:r(midpoint),conservative_rounded_b_window:wB,conservative_ci_midpoint_window:wMid,
   midpoint_and_b_can_overlap:Math.max(wB[0],wMid[0])<=Math.min(wB[1],wMid[1])};
});
const f=x.original.floor_pct;
const pct=Object.keys(f.results).map(field=>{
 const q=f.results[field],w=f.discussion[field],d=r(q-w);
 return {field,results_pct:q,discussion_pct:w,delta_percentage_points:d,same_point_compatible_under_one_decimal_if_same_statistic:Math.abs(d)<=.1};
});
if(zz.filter(z=>!z.midpoint_and_b_can_overlap).map(z=>z.field).join()!=="Bowel Irritability"||pct[1].results_pct!==pct[1].discussion_pct)throw Error("Control reading failed");
console.log(JSON.stringify({ordinary_symmetric_ci_check:zz,published_floor_pct_comparison:pct},null,2));
