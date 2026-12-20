'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const z=(x)=>Number(x.toFixed(9));
const dp=(s)=>(typeof s==='string' && /^\d+\.\d$/.test(s)) ? BigInt(s.replace('.','')) : (()=>{throw Error('expected fixed one-decimal string')})();
function hits(p,n){
  const v=dp(p), d=BigInt(n), arr=[];
  for(let k=0;k<=n;k++){
    const l=2000n*BigInt(k);
    if(l>=(2n*v-1n)*d && l<=(2n*v+1n)*d)arr.push(k);
  }
  return arr;
}
function countWindow(p,n){
  const v=Number(dp(p));
  return [z(n*(2*v-1)/2000),z(n*(2*v+1)/2000)];
}
const scalc=(x)=>Number(dp(x))/10;
const [whole,community,assisted,nursing]=data.settings;
const groups=[community,assisted,nursing];
assert.strictEqual(groups.reduce((n,g)=>n+g.n,0),whole.n);
const candidates=Object.fromEntries(data.settings.map(g=>[g.id,g.ceiling_pct.map(p=>hits(p,g.n))]));
const decomposition=data.columns.slice(1).map((name,i)=>{
  const j=i+1; const counts=groups.map(g=>candidates[g.id][j]);
  assert(counts.every(x=>x.length===1) && candidates[whole.id][j].length===1);
  const sum=counts.reduce((n,x)=>n+x[0],0);
  return {name,setting_counts:counts.map(x=>x[0]),sum,all_count:candidates[whole.id][j][0],exact_equal:sum===candidates[whole.id][j][0]};
});
const alt=[];
for(let n=1;n<=assisted.n;n++)for(const k of hits(assisted.ceiling_pct[0],n))alt.push([n,k]);
const nurseUpper=z(scalc(nursing.total_max)+0.05);
const cap=scalc(data.common_score_ceiling_for_conditional_check);
assert(nurseUpper<cap);
const theoreticalNurse=0;
assert(candidates[whole.id][0].length===1 && candidates[community.id][0].length===1);
const residual=candidates[whole.id][0][0]-candidates[community.id][0][0]-theoreticalNurse;
const mean=groups.reduce((acc,g)=>acc+g.n*scalc(g.total_mean),0)/whole.n;
const mw=[z(mean-0.05),z(mean+0.05)];
const aw=[z(scalc(whole.total_mean)-0.05),z(scalc(whole.total_mean)+0.05)];
const output={
  rules:{table_denominators:"specified in Table 3; no claim as to the actual analysis file",ratios:"single equally weighted empirical rate; closed half-unit rounding envelope",theoretical_ceiling:"a conditional shared scale ceiling of 100 and same case partition"},
  ceiling_counts_candidates_at_printed_n:candidates,
  assisted_total:{
    printed_percent:assisted.ceiling_pct[0],printed_n:assisted.n,count_window:countWindow(assisted.ceiling_pct[0],assisted.n),
    nearest_one_decimal_rates_for_1_and_2:[1,2].map(k=>({k,rate_percent:z(k*100/assisted.n),display:(k*100/assisted.n).toFixed(1)})),
    smaller_denominator_candidates_as_n_k:alt,max_candidate_n:Math.max(...alt.map(x=>x[0])),minimum_n_difference:assisted.n-Math.max(...alt.map(x=>x[0]))
  },
  domain_partition:decomposition,
  domains_with_exact_count_partition:decomposition.filter(x=>x.exact_equal).length,
  total_partition_conditioned_on_common_upper_bound:{
    nursing_printed_observed_max:nursing.total_max,nursing_upper_rounding_envelope:nurseUpper,common_ceiling:cap,nursing_count:theoreticalNurse,
    nursing_count_from_printed_rate_independent_of_max:candidates[nursing.id][0],
    all_count:candidates[whole.id][0][0],community_count:candidates[community.id][0][0],assisted_implied_count:residual,
    assisted_implied_rate_percent:z(100*residual/assisted.n),assisted_implied_display:(100*residual/assisted.n).toFixed(1),
  },
  rounded_total_mean_positive_control:{
    weighted_printed_group_means:z(mean),group_implied_interval:mw,printed_all_mean_interval:aw,
    overlapping_interval:[Math.max(mw[0],aw[0]),Math.min(mw[1],aw[1])]
  }
};
assert.strictEqual(output.domains_with_exact_count_partition,5);
assert.deepStrictEqual(candidates[assisted.id][0],[]);
assert.strictEqual(output.assisted_total.minimum_n_difference,39);
assert.strictEqual(residual,2);
assert(output.rounded_total_mean_positive_control.overlapping_interval[0]<=output.rounded_total_mean_positive_control.overlapping_interval[1]);
process.stdout.write(JSON.stringify(output,null,2)+'\n');
