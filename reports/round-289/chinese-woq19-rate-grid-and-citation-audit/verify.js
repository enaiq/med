/* Check aggregate proportions using an exact integer grid. */
"use strict";
const fs = require("node:fs"), path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function window(n,p,inclusive_upper=false){
  const rows=[];
  for(let d=1;d<=n;d++) for(let k=0;k<=d;k++){
    let left=(2*p-1)*d, right=(2*p+1)*d, got=20000*k;
    if(left<=got && (inclusive_upper?got<=right:got<right)) rows.push({k,n:d,percent:100*k/d});
  }
  return rows;
}
function nearest(n,p){
  let best,dist=Infinity;
  for(let d=1;d<=n;d++)for(let k=0;k<=d;k++){
    const pct=100*k/d, error=Math.abs(pct-p/100);
    if(error<dist){dist=error;best={k,n:d,percent:pct,error_in_percentage_points:dist};}
  }
  return best;
}
function pctRound(n,d){return Math.round(10000*n/d);}
const rates=x.adjacent_reported_rates_anonymous.map(r=>{
  const g=x.groups_anonymous.find(g=>g.group===r.group), v=r.reported_percent_x100;
  return {...r,ordinary_n_at_most_completed:window(g.completed,v),ordinary_n_at_most_enrolled:window(g.enrolled,v),
         conservative_closed_n_at_most_enrolled:window(g.enrolled,v,true), nearest_from_enrolled_upper_bound:nearest(g.enrolled,v)};
});
const target=rates.find(r=>r.reported_percent_x100===9763);
const completion=x.groups_anonymous.map(g=>({...g,raw_percentage:100*g.completed/g.enrolled,consistent:pctRound(g.completed,g.enrolled)===g.completion_percent_x100}));
if(target.ordinary_n_at_most_completed.length || target.ordinary_n_at_most_enrolled.length || target.conservative_closed_n_at_most_enrolled.length || !completion.every(g=>g.consistent)) throw new Error("grid or completion-control mismatch");
console.log(JSON.stringify({rounding_interval_percent:[97.625,97.635],rates,completion},null,2));
