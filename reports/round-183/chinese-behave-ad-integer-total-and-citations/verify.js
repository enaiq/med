'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const N=data.published_n_per_arm;
const [minScore,maxScore]=data.score_support;
const ticks=x=>BigInt(String(x).replace('.',''));
const closed=x=>[2n*ticks(x)-1n,2n*ticks(x)+1n];
const ceil=(x,y)=>(x+y-1n)/y;
const asNum=(x,y)=>Number(x)/Number(y);
const out6=x=>+x.toFixed(6);
const sequence=(a,b)=>Array.from({length:Math.max(0,Number(b-a+1n))},(_,i)=>Number(a)+i);
function sums(row,n){
  const k=BigInt(n),[m0,m1]=closed(row.mean);
  return sequence(ceil(k*m0,200n), (k*m1)/200n).filter(x=>x>=minScore*n&&x<=maxScore*n);
}
function summarize(row,n,s){
  const k=BigInt(n),S=BigInt(s),[v0,v1]=closed(row.sd);
  const den=k*40000n;
  const q=v=>S*S*40000n+k*(k-1n)*v*v;
  const lo=q(v0), hi=q(v1);
  const qList=sequence(ceil(lo,den),hi/den);
  const cand=qList.filter(x=>(x-s)%2===0&&x>=0&&x<=n*maxScore*maxScore);
  return {qWindow:[asNum(lo,den),asNum(hi,den)],qList,cand};
}
function stats(row){
  const r=[];
  for(let n=2;n<=N;n++)for(const s of sums(row,n))for(const q of summarize(row,n,s).cand)
    r.push({n,m:s/n,v:(n*q-s*s)/(n*(n-1))});
  return r;
}
function intersect(a,b){return a.filter(n=>b.includes(n))}
function t(a,b,welch){
  const d=welch?a.v/a.n+b.v/b.n:((a.n-1)*a.v+(b.n-1)*b.v)/(a.n+b.n-2)*(1/a.n+1/b.n);
  return (a.m-b.m)/Math.sqrt(d);
}
function combine(a,b){return a.flatMap(x=>b.map(y=>[x,y]))}
function tSummary(pairs,welch,printed){
  const values=pairs.map(p=>t(p[0],p[1],welch));
  return {max:out6(Math.max(...values)),rounded_matches:values.filter(x=>Math.abs(x-printed)<=.0005).length};
}
function roundBounds(rowA,rowB){
  const a=+rowA.mean,b=+rowB.mean,s=+rowA.sd,u=+rowB.sd;
  const dMax=Math.sqrt(((s+.005)**2+(u+.005)**2)/N);
  const dMin=Math.sqrt(((s-.005)**2+(u-.005)**2)/N);
  return {t_from_printed_moments:out6((a-b)/Math.sqrt((s*s+u*u)/N)),t_allowing_rounding:[out6((a-b-.010)/dMax),out6((a-b+.010)/dMin)]};
}
const sets=data.rows.map(stats);
const groupSets=sets.map(x=>[...new Set(x.map(a=>a.n))]);
const rows=data.rows.map((row,i)=>{
  const [lo,hi]=closed(row.mean).map(x=>Number(x)*N/200);
  const audit=sums(row,N).map(s=>{
    const a=summarize(row,N,s);
    return {sum_score:s,sum_squared_window:a.qWindow.map(out6),integer_square_sums_before_parity:a.qList,after_parity_count:a.cand.length};
  });
  return {arm:row.arm,time:row.time,sum_score_window_at_44:[lo,hi],mean_candidates_at_44:audit.length,square_audit_if_mean_compatible:audit,necessary_n_2_through_44:groupSets[i]};
});
const tests=Object.keys(data.between_t_control_minus_observation).map((time,i)=>{
  const pairs=combine(sets[i],sets[2+i]);
  const shown=data.between_t_control_minus_observation[time];
  return {time,printed_t:+shown.t,printed_P:+shown.P,
    same_printed_N_positive_control:roundBounds(data.rows[i],data.rows[2+i]),
    candidate_pairs_after_necessary_tests:pairs.length,
    allowing_smaller_or_unequal_n_pooled:tSummary(pairs,false,+shown.t),
    allowing_smaller_or_unequal_n_Welch:tSummary(pairs,true,+shown.t)};
});
const res={rows,shared_pre_post_n_by_arm:{control:intersect(groupSets[0],groupSets[1]),observation:intersect(groupSets[2],groupSets[3])},tests};
assert.deepEqual(rows.map(r=>r.mean_candidates_at_44),[0,0,0,1]);
assert.deepEqual(rows[3].square_audit_if_mean_compatible,[{sum_score:807,sum_squared_window:[14935.068311,14936.590511],integer_square_sums_before_parity:[14936],after_parity_count:0}]);
assert.deepEqual(res.shared_pre_post_n_by_arm,{control:[40],observation:[]});
assert.equal(tests[1].allowing_smaller_or_unequal_n_pooled.max,1.952468);
assert.equal(tests[1].allowing_smaller_or_unequal_n_Welch.max,1.951482);
assert(tests[1].allowing_smaller_or_unequal_n_pooled.max < tests[1].printed_t-.0005);
assert(tests[1].allowing_smaller_or_unequal_n_Welch.max < tests[1].printed_t-.0005);
for(const test of tests){
  const bounds=test.same_printed_N_positive_control.t_allowing_rounding;
  assert(bounds[0]<=test.printed_t+.0005 && bounds[1]>=test.printed_t-.0005);
}
process.stdout.write(JSON.stringify(res,null,2)+'\n');
