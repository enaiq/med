"use strict";
const fs=require("node:fs"),path=require("node:path");
const o=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const t=o.fitted_models,n=o.study.completed_n;
const cols=["AIC","BIC","aBIC"];
function cents(z){return Math.round(Number(z)*100);}
const rankings=cols.map(col=>{
 const rows=t.map(x=>({classes:x.classes,cents:cents(x[col])})).sort((a,b)=>a.cents-b.cents||a.classes-b.classes);
 const base=rows[0].cents;
 return {column:col,ascending_class_order:rows.map(v=>v.classes),minimum:base/100,
   best_class_count:rows[0].classes,
   three_class_minus_minimum:(cents(t.find(y=>y.classes===3)[col])-base)/100};
});
// Optional fit-table coherence check: given two-decimal printed log likelihood and indices,
// use conservative closed rounding windows and compare one common log likelihood per row.
const criterionCompatibility=t.map(row=>{
 const k=row.k, ll=Number(row.loglik), offsets=[2*k,k*Math.log(n),k*Math.log((n+2)/24)];
 const windows=[[ll-.005,ll+.005],...cols.map((c,j)=>{
   const v=Number(row[c]);return [(offsets[j]-v-.005)/2,(offsets[j]-v+.005)/2];
 })];
 const common=[Math.max(...windows.map(v=>v[0])),Math.min(...windows.map(v=>v[1]))];
 return {classes:row.classes,common_loglik_window:common,has_common_window:common[0]<=common[1]};
});
console.log(JSON.stringify({rankings,criterionCompatibility,
  ref26_profile_lists_cognition:o.direct_ref_26.printed_domains.some(v=>/cognit/i.test(v))},null,2));
