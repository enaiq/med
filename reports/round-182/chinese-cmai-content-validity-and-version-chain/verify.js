'use strict';
const fs=require('node:fs'),p=require('node:path'),assert=require('node:assert/strict');
const x=JSON.parse(fs.readFileSync(p.join(__dirname,'inputs.json'),'utf8')).primary;
const m=x.short_form_items,n=x.expert_roles_count,D=n*m,rounded=a=>Number(a.toFixed(9));
function encode(n,s){
 const d=s.split('.')[1].length,pow=10**d,w=Math.round(Number(s)*pow),low=(2*w-1)*n,high=(2*w+1)*n, counts=[];
 for(let k=0;k<=n;k++)if(low<=2*pow*k&&2*pow*k<=high)counts.push(k);
 return {n,printed:s,count_window:[rounded(low/(2*pow)),rounded(high/(2*pow))],counts};
}
const lo=encode(n,x.clarity_printed_item_range[0]), pos=encode(n,x.clarity_printed_item_range[0].replace('-',''));
const clarity=encode(D,x.clarity_printed_scale_cvi),relev=encode(n,x.relevance_printed_cvi_for_each);
assert.strictEqual(lo.counts.length,0);
assert.deepStrictEqual(pos.counts,[2]);assert.deepStrictEqual(clarity.counts,[33]);assert.deepStrictEqual(relev.counts,[3]);
const totalYes=relev.counts[0]*m+clarity.counts[0],total=2*D,abs=encode(total,x.abstract_overall_cvi);
assert(abs.counts.includes(totalYes));
const levels=Array.from({length:n+1},(_,j)=>j/n), failing=levels.map(r=>r<=Number(x.individual_threshold_discussion)), fails=[],posExamples=[];
for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++){
 const d=m-a-b-c,cs=[a,b,c,d];
 if(cs.reduce((acc,k,i)=>acc+k*i,0)!==clarity.counts[0])continue;
 fails.push(cs.reduce((acc,k,i)=>acc+(failing[i]?k:0),0));
 if(!a&&!b)posExamples.push({count_r_two_thirds:c,count_r_one:d});
}
const result={
 scope:"unweighted nonnegative vote proportions; common panel in declared dimensions",
 item_cvi_display_grid:levels.map(r=>r.toFixed(2)),signed_lower_bound:lo,positive_sign_candidate:pos,
 clarity_scale_cvi:clarity,relevance_cvi_for_each:relev,
 combined_candidate:{totalYes,total,value:rounded(totalYes/total),display:(totalYes/total).toFixed(2),abstract_window:abs},
 count_below_individual_criterion_envelope_if_same_three_experts:[Math.min(...fails),Math.max(...fails)],
 if_all_item_proportions_at_least_two_thirds:posExamples
};
assert.deepStrictEqual(result.count_below_individual_criterion_envelope_if_same_three_experts,[3,9]);
assert.deepStrictEqual(posExamples,[{count_r_two_thirds:9,count_r_one:5}]);
process.stdout.write(JSON.stringify(result,null,2)+'\n');
