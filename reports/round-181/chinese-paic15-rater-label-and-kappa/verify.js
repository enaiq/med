'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const fmt=x=>Number(x.toFixed(9));
const props=['estimate','lower','upper'];
const sameIcc=Object.fromEntries(props.map(k=>[k,Number(d.icc_same_fields.abstract_and_results[k]).toFixed(2)===d.icc_same_fields.discussion[k]]));
function enumerate(N,s){
 const k=Math.round(Number(s)*1000), result=[];
 for(let a=0;a<=N;a++)for(let b=0;b<=N-a;b++)for(let c=0;c<=N-a-b;c++){
   const e=N-a-b-c, exp=(a+b)*(a+c)+(c+e)*(b+e), den=N*N-exp, num=N*(a+e)-exp;
   if(den>0 && 2000*num>=(2*k-1)*den && 2000*num<=(2*k+1)*den)result.push([a,b,c,e]);
 }
 return result;
}
function summaryOnly(numbers,spec){
 const [a,b,c,e]=numbers.map(x=>x/spec.n),p=[a,b,c,e],po=a+e,pe=(a+b)*(a+c)+(c+e)*(b+e),k=(po-pe)/(1-pe);
 const expGrad=[2*a+b+c,a+2*c+e,a+2*b+e,b+c+2*e],obsGrad=[1,0,0,1];
 const g=obsGrad.map((x,i)=>x/(1-pe)+(po-1)*expGrad[i]/(1-pe)**2);
 const mg=g.reduce((sum,x,i)=>sum+p[i]*x,0);
 const v=g.reduce((sum,x,i)=>sum+p[i]*(x-mg)**2,0)/spec.n;
 const z=1.959963984540054*Math.sqrt(v), endpoints=[k-z,k+z], rounded=endpoints.map((v,i)=>v.toFixed(spec.ci[i].split('.')[1].length));
 return {group:spec.id,n:spec.n,kappa:fmt(k),untruncated_wald_ci:endpoints.map(fmt),rounded,published:spec.ci,endpoints_match:rounded.map((r,i)=>r===spec.ci[i])};
}
const r=d.kappa_rows;
assert.strictEqual(r[0].n,r[1].n+r[2].n);
const g=r.map(x=>enumerate(x.n,x.estimate));
const allowed=new Set(g[0].map(x=>x.join(',')));
let fits=0,stable=null;
for(const left of g[1])for(const right of g[2]){
 const whole=left.map((x,i)=>x+right[i]);
 if(!allowed.has(whole.join(',')))continue;
 ++fits;
 const summary=[whole,left,right].map((x,i)=>summaryOnly(x,r[i]));
 if(stable)assert.deepStrictEqual(stable,summary);else stable=summary;
}
assert.deepStrictEqual(g.map(x=>x.length),[12,4,4]);
assert.strictEqual(fits,4);
assert(stable && stable.flatMap(x=>x.endpoints_match).every(Boolean));
assert(Object.values(sameIcc).every(Boolean));
process.stdout.write(JSON.stringify({
 assumptions:"ordinary unweighted Cohen kappa; same fixed two Chinese raters and complete case partitions by diagnosis; display uses closed half unit rounding envelopes; intervals reproduced as unbounded positive-variance normal Wald",
 different_icc_labels_despite_three_rounded_numeric_matches:{abstract_results:d.icc_same_fields.abstract_and_results.culture_label,discussion:d.icc_same_fields.discussion.culture_label,three_fields_match:sameIcc},
 admissible_per_group_counts:g.map(x=>x.length),simultaneously_compatible_ordered_combinations:fits,
 aggregate_reconstruction:stable,
 no_candidate_cells_in_output:true
},null,2)+'\n');
