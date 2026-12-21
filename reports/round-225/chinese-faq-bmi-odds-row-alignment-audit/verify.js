"use strict";
const fs = require("node:fs"), path = require("node:path");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const z95=1.959963984540054, pow10=d=>10**d;
const half=(n,d,places)=>Math.floor((2*n*pow10(places)+d)/(2*d));
const round=(x,d)=>Number(x.toFixed(d));
// Two-sided normal tail from the convergent series for erf,
// at the moderate z values used here.
function normalP(z) {
  const x=Math.abs(z)/Math.SQRT2;
  let u=x,sum=x;
  for(let j=1;j<100;j++){
    u*=-x*x/j;sum+=u/(2*j+1);
    if(Math.abs(u)<1e-16) break;
  }
  return 1-2/Math.sqrt(Math.PI)*sum;
}
function orWald(exposed,ref) {
  const ai=exposed.independent,ad=exposed.dependent,bi=ref.independent,bd=ref.dependent;
  const or=ad*bi/(ai*bd),se=Math.sqrt(1/ai+1/ad+1/bi+1/bd);
  const l=Math.log(or);
  return [or,Math.exp(l-z95*se),Math.exp(l+z95*se),normalP(l/se)];
}
const same=(x,y)=>x.every((z,i)=>z===y[i]);
const n=a.guangzhou.table1_BMI;
const keys=["independent","dependent"];
const counts=Object.fromEntries(keys.map(k=>[k,n.reduce((s,r)=>s+r[k],0)]));
const total=counts.independent+counts.dependent;
const sums=n.reduce((acc,row)=>{
  const col=row.independent+row.dependent;
  for(const k of keys){
    const e=col*counts[k]/total;
    acc.pearson+=(row[k]-e)**2/e;acc.lrd+=2*row[k]*Math.log(row[k]/e);
  }
  return acc;
},{pearson:0,lrd:0});
const sf3=v=>normalP(Math.sqrt(v))+Math.sqrt(2*v/Math.PI)*Math.exp(-v/2);
const tests={
  df:3,
  likelihood_ratio:{stat:round(sums.lrd,12),p:round(sf3(sums.lrd),12)},
  pearson:{stat:round(sums.pearson,12),p:round(sf3(sums.pearson),12)}
};
tests.lr_matches_print=round(sums.lrd,3)===a.guangzhou.table1_BMI_omnibus.stat&&
  round(sf3(sums.lrd),3)===a.guangzhou.table1_BMI_omnibus.p;
const shifted=n.slice(1).map((row,j)=>{
  const raw=orWald(row,n[0]),r=raw.map(x=>round(x,3));
  return {computed_label:row.label,reference:n[0].label,values:raw.map(x=>round(x,12)),rounded_3dp:r,
    publication_label_for_match:n[j].label,same_previous_row:same(r,n[j].printed),same_labeled_row:same(r,row.printed)};
});
const pos=a.guangzhou.other_rows.map(r=>{
  const rounded=orWald(r.exposed,r.ref).map(x=>round(x,3));
  return {label:r.label,computed:rounded,printed:r.printed,all_match:same(rounded,r.printed)};
});
const ors=n.flatMap((row,i)=>n.filter((_,j)=>i!==j).map(ref=>round(orWald(row,ref)[0],3))).sort((x,y)=>x-y);
const minSE=Math.sqrt(4/counts.independent+4/counts.dependent),[o,l,u]=n[3].printed;
const maxSE=Math.log((u+0.0005)/(l-0.0005))/(2*z95);
const f=a.shandong_rural,N=f.n,d=f.dementia,nd=N-d;
const eq=(shown,nDec,num,den)=>half(num,den,nDec)===Math.round(shown*pow10(nDec));
const solutions=[];
let direct=0;
for(let tp=0;tp<=d;tp++){
  if(eq(f.sensitivity_percent,1,100*tp,d)) direct++;
  for(let tn=0;tn<nd;tn++){
    if(eq(f.specificity_percent,1,100*tn,nd)&&eq(f.accuracy,3,tp+tn,N)&&eq(f.lr_positive,2,tp*nd,d*(nd-tn))){
      const d2=half(100*tp,d,2);
      solutions.push({tp,tn,sensitivity_percent:round(100*tp/d,12),
        sensitivity_direct_1dp:half(100*tp,d,1)/10,
        sensitivity_stage_2dp:d2/100,
        sensitivity_stage_2_then_1dp:half(d2,100,1)/10,
        specificity_percent:round(100*tn/nd,12),accuracy:round((tp+tn)/N,12),lr_positive:round(tp*nd/(d*(nd-tn)),12)});
    }
  }
}
const result={
  guangzhou:{BMI_count_totals:counts,BMI_omnibus:tests,shifted,
    match_count:shifted.reduce((q,m)=>q+(m.same_previous_row?4:0),0),controls:pos,
    all_ordered_pair_crude_ORs_3dp:ors,obesity_OR_matches_a_direct_pair_at_3dp:ors.includes(o),
    obesity_log_SE_bounds:{from_printed_CI_maximum:round(maxSE,12),from_any_crude_category_pair_minimum:round(minSE,12)},
    obesity_tiny_interval_separate:maxSE<minSE,ssrs_published_output:a.guangzhou.table2_SSRS_cell},
  shandong:{prevalence_pct:round(100*d/N,12),prevalence_matches:eq(f.prevalence_percent,1,100*d,N),
    sensitivity_one_stage_possible_numerators:direct,number_matching_specificity_accuracy_lr:solutions.length,candidates:solutions}
};
if(result.guangzhou.match_count!==12||!pos.every(p=>p.all_match)||!tests.lr_matches_print||
  result.guangzhou.obesity_OR_matches_a_direct_pair_at_3dp||!(minSE>maxSE)||
  direct!==0||solutions.length!==1||solutions[0].tp!==79||solutions[0].tn!==659||
  solutions[0].sensitivity_stage_2_then_1dp!==f.sensitivity_percent) throw new Error("audit control failed");
console.log(JSON.stringify(result,null,2));
