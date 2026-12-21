"use strict";
const fs = require("node:fs");
const path = require("node:path");
const {study:s,positive_controls:c} = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const r3=x=>Math.round(x*1e3)/1e3;
const r2=x=>Math.round(x*1e2)/1e2;
// Quantile blend weights in 48ths; q=1,2,3 means p=q/4.
function weight(n,q,type) {
  const m=[0,0,0,-24,0,24,12*q,48-12*q,4*(q+4),3*(q+6)][type];
  const h=12*n*q+m, j=Math.floor(h/48), a=h-48*j;
  if(j<1 || j>=n) return 0;
  if(type===1) return a===0?0:48;
  if(type===2) return a===0?24:48;
  if(type===3) return a===0 && j%2===0?0:48;
  return a;
}
function onGrid(value,decimals,q,nMax,step,max,minN=1) {
  const scale=10**decimals, v=Math.round(scale*value);
  let hit=0;
  for(let n=minN;n<=nMax;n++) for(let ty=1;ty<=9;ty++){
    const g=weight(n,q,ty);
    let ok=false;
    for(let x=0;x<=max;x+=step) for(let y=x;y<=max;y+=step){
      const u=(48-g)*x+g*y;
      // Half-open conventional nearest-rounding interval; exact integer comparisons.
      if(48*(2*v-1)<=2*scale*u&&2*scale*u<48*(2*v+1))ok=true;
    }
    if(ok)hit++;
  }
  return hit;
}
const qs=[{label:"Q1",value:s.quartile_1,q:1},{label:"Q3",value:s.quartile_3,q:3}];
const grid=qs.map(x=>({quartile:x.label,printed:x.value,n_142_compatible_algorithms:onGrid(x.value,2,x.q,s.sample_n,s.reference_step,s.score_max,s.sample_n),n_1_to_142_compatible_pairs:onGrid(x.value,2,x.q,s.sample_n,s.reference_step,s.score_max),unscaled_0_to_20_n142_compatible_algorithms:onGrid(x.value,2,x.q,s.sample_n,1,20,s.sample_n)}));
const f=(chi,nMinus)=>Math.sqrt((chi/s.df-1)/(s.sample_n-nMinus));
const h=Math.sqrt(s.chi_square/2);
let term=h, sum=h;
for(let i=1;i<=38;i++){term*=-(h*h)/i;sum+=term/(2*i+1);}
const p=1-(2/Math.sqrt(Math.PI))*sum; // Exact identity for df=1.
const results={discriminant:{methods_printed_relation:s.methods_relation,results_printed_relation:s.results_relation,sqrt_ave:Math.sqrt(s.ave),sqrt_ave_rounded:r3(Math.sqrt(s.ave)),external_r:s.drs_r},drs_quartile_grid:grid,ordinary_unscaled_cfa:{rmsea_n_minus_1:f(s.chi_square,1),rmsea_n_minus_1_rounding_range:[f(s.chi_square-.0005,1),f(s.chi_square+.0005,1)],rmsea_n_alternative_range:[f(s.chi_square-.0005,0),f(s.chi_square+.0005,0)],chi_square_df1_p:p,p_rounded:r3(p)},count_positive_controls:c.table2_counts.map((v,i)=>r2(100*v/s.sample_n)===c.table2_percentages[i])};
console.log(JSON.stringify(results,null,2));
