/* Reproduce solely from the four printed/aggregate cell counts; no external or patient-level input. */
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const printed = x.table_2.family_history;
const pos=x.definitions.icd_screen_positive, neg=x.definitions.icd_screen_negative, family=x.definitions.reported_family_history_total;
function choose(n,k){
  if(k<0 || k>n) return 0;
  let y=1;
  for(let i=1;i<=Math.min(k,n-k);i++)y*= (n-i+1)/i;
  return y;
}
function fisherTwoSided([a,b,c,d]){
  const n=a+b+c+d, gen=a+b, occ=a+c;
  const msg=i=>choose(occ,i)*choose(n-occ,gen-i)/choose(n,gen);
  const obs=msg(a);
  let p=0;
  for(let i=Math.max(0,gen+occ-n);i<=Math.min(gen,occ);i++){const t=msg(i);if(t<=obs*(1+1e-12)) p+=t;}
  return Math.min(1,p);
}
function gaussianTwoSided(z){
  // Simpson integration of the standard normal density from 0 to |z|.
  const _n=4096,h=Math.abs(z)/_n;
  const f=u=>Math.exp(-u*u/2)/Math.sqrt(2*Math.PI);
  let acc=f(0)+f(_n*h);
  for(let j=1;j<_n;j++) acc+=(j%2===0?2:4)*f(j*h);
  return Math.max(0,1-2*acc*h/3);
}
function logit([a,b,c,d]){
  if(Math.min(a,b,c,d)===0)return null;
  const odds=a*d/(b*c), B=Math.log(odds);
  const sigma=Math.sqrt(1/a+1/b+1/c+1/d), q=1.959963984540054;
  return {or:odds,beta:B,se:sigma,z:B/sigma,p:gaussianTwoSided(B/sigma),ci95:[Math.exp(B-q*sigma),Math.exp(B+q*sigma)]};
}
function atPrint(row){return {beta:row.beta.toFixed(2),se:row.se.toFixed(2),z:row.z.toFixed(2),p:row.p.toFixed(2),or:row.or.toFixed(2),ci95:row.ci95.map(p=>p.toFixed(2))};}
const observed=x.table_1.family_history_dichotomized;
const grid=[];
for(let m=0;m<=family;m++){
  const k=family-m;
  const v=[m,k,pos-m,neg-k];
  if(v.some(q=>q<0)) continue;
  const fit=logit(v);
  grid.push({cells:v,ordinary_logit:fit,at_print:fit?atPrint(fit):null,matches_all_table_2_display_fields:fit?JSON.stringify(atPrint(fit))===JSON.stringify(printed):false});
}
const positive_controls=Object.entries(x.table_2.positive_control_or).map(([k,p])=>{
 const row=logit(x.table_1[k]);
 return {field:k,ordinary_or:row.or,printed_or:p,or_rounds_to_print:row.or.toFixed(2)===p};
});
const fits=grid.filter(d=>d.matches_all_table_2_display_fields);
if(pos+neg!==x.definitions.reported_total||fits.length!==1||!positive_controls.every(e=>e.or_rounds_to_print))throw new Error("Positive or uniqueness control failed");
console.log(JSON.stringify({observed_table_1:{cells:observed,two_sided_fisher:fisherTwoSided(observed),ordinary_logit:logit(observed),screen_positive_percent:100*pos/(pos+neg)},observed_table_2:printed,matching_grid_cells:fits.map(k=>k.cells),only_matching_candidate:fits[0],grid,positive_controls},null,2));
