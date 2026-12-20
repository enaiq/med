'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const z=x=>Number(x.toFixed(9));
const milli=s=>{assert(/^-?\d+\.\d{3}$/.test(s));return Math.round(1000*Number(s));};
function erfc(x){
  const t=1/(1+0.3275911*x);
  return ((((1.061405429*t-1.453152027)*t+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x);
}
function auditWald(r){
  const [b,l,h,p]=r.map(Number);
  const se=(h-l)/(2*1.959963984540054);
  const pv=erfc(Math.abs(b)/(Math.SQRT2*se));
  return {se:z(se),computed_p:z(pv),rounded_p:pv.toFixed(3),published_p:r[3],same_display:pv.toFixed(3)===r[3]};
}
const {rows,parameters}=d.gee;
assert.strictEqual(rows.length,6);
const component=rows.slice(0,-1), total=rows[rows.length-1];
const sums=parameters.map((parameter,i)=>{
  const sum=component.reduce((s,row)=>s+milli(row[i+1][0]),0);
  const t=milli(total[i+1][0]), delta=t-sum;
  const half=(component.length+1)/2;
  const deltaRange=[(delta-half)/1000,(delta+half)/1000];
  return {parameter,sum_components:sum/1000,printed_total:t/1000,total_minus_sum:delta/1000,closed_rounding_range:deltaRange,zero_in_range:deltaRange[0]<=0&&deltaRange[1]>=0};
});
const wr=rows.map(([outcome,...report])=>({outcome,results:parameters.map((parameter,i)=>({parameter,...auditWald(report[i])}))}));
const matches=wr.flatMap(x=>x.results).filter(x=>x.same_display).length;
const output={
  additivity_conditions:["total equals the unweighted sum of the five comparable domain scores","identity-link linear GEE on identical analysis rows and design","common working covariance/weight matrix across outcomes"],
  sum_and_printed_total:sums,
  wald_check:{condition:"Two-sided asymptotic normal Wald confidence intervals and tests",matches,checked:rows.length*parameters.length,details:wr},
  reference_controls:{
    kuo_equal_retest_icc:d.reference_chain.li.printed_retest_reliability===d.reference_chain.kuo.printed_retest_icc,
    kuo_equal_alpha:d.reference_chain.li.printed_alpha===d.reference_chain.kuo.printed_alpha,
    original_paired_roles:d.reference_chain.smith.roles,
    original_subgroup_correlation:d.reference_chain.smith.n_and_r,
    original_contrast_doi:d.reference_chain.smith.contrast_source_doi
  }
};
assert.deepStrictEqual(sums.map(x=>x.zero_in_range),[true,true,false]);
assert.deepStrictEqual(sums[2].closed_rounding_range,[0.074,0.08]);
assert.strictEqual(matches,18);
process.stdout.write(JSON.stringify(output,null,2)+'\n');
