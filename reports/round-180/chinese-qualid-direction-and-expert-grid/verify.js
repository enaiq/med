'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const z=x=>Number(x.toFixed(9));
function windows(n, pct){
  const vals=[];
  for(let k=0;k<=n;k++)if(200*k>=(2*pct-1)*n && 200*k<=(2*pct+1)*n)vals.push(k);
  return {n,percent_window:[pct-.5,pct+.5],numerator_window:[z(n*(pct-.5)/100),z(n*(pct+.5)/100)],compatible_k:vals};
}
function integrateCosPow(a,b,degrees){
 const steps=4096,step=(b-a)/steps;
 const f=(t)=>Math.cos(t)**(degrees-1);
 let sum=f(a)+f(b);
 for(let i=1;i<steps;i++)sum+=(i%2===0?2:4)*f(a+i*step);
 return sum*step/3;
}
function p_t(t,deg){
 const half=Math.PI/2, from=Math.atan(Math.abs(t)/Math.sqrt(deg));
 return integrateCosPow(from,half,deg)/integrateCosPow(0,half,deg);
}
const n=d.chen_2023.n_each_from_abstract;
const all=d.chen_2023.rows.map(r=>{
 const [a,b,sdA,sdB]=[r.first_mean,r.second_mean,r.first_sd,r.second_sd].map(Number);
 const dt=a-b,se=Math.sqrt((sdA**2+sdB**2)/n),t=dt/se;
 const obsSign=r.first_label==="Observation"?1:-1;
 const mid=dt*obsSign, depth=.1;
 return {
 id:r.id,first_label:r.first_label,second_label:r.second_label,
 printed_t:r.printed_t,first_minus_second_from_printed_means:z(dt),
 computed_pooled_t:z(t),computed_t_3d_display:t.toFixed(3),matches_t_at_print_precision:t.toFixed(3)===r.printed_t,
 df:2*n-2,computed_two_sided_p:p_t(t,2*n-2),printed_p:r.printed_p,
 observation_minus_control_from_printed_headers:z(mid),
 wide_envelope_at_printed_mean_precision:[z(mid-depth),z(mid+depth)]
 };
});
const {expert_panel_size:k,rated_dimensions_named:f,qualid_item_count:m,lower_printed_percent:v}=d.leung_2020;
const min=Array.from({length:100},(_,i)=>windows(i+1,v)).find(w=>w.compatible_k.length);
const panel_approval={
 printed_expert_range:[v,d.leung_2020.upper_printed_percent],
 single_decision_per_panelist:windows(k,v),
 same_item_both_reported_dimensions_pooled:windows(k*f,v),
 smallest_compatible_denominator:min,
 cross_item_averaging_alternative:{...windows(k*m,v),sample_candidate_reconstruction:z(100*57/(k*m))},
 overall_agreement_observed_in_prose_percent:100*d.leung_2020.overall_agreement_experts/k
};
assert(all.every(x=>x.matches_t_at_print_precision));
assert.deepStrictEqual(all[1].wide_envelope_at_printed_mean_precision,[9.7,9.9]);
assert.strictEqual(panel_approval.single_decision_per_panelist.compatible_k.length,0);
assert.strictEqual(panel_approval.same_item_both_reported_dimensions_pooled.compatible_k.length,0);
assert.strictEqual(min.n,19);
assert.deepStrictEqual(min.compatible_k,[14]);
assert.deepStrictEqual(panel_approval.cross_item_averaging_alternative.compatible_k,[57]);
process.stdout.write(JSON.stringify({assumptions:"Published group labels and sample counts; equal weights and closed rounding intervals. The aggregate alternate computation does not infer the actual expert voting method.",table_tests:all,panel_approval},null,2)+'\n');
