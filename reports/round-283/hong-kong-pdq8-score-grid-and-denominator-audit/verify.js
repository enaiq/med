'use strict';
const fs=require('node:fs');
const path=require('node:path');
const a=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const num=a.score_scale.index_coefficient_num, den=a.score_scale.index_coefficient_den, k=num/den;
function sums(row,n){
  const d=10**row.mean_digits, m=Math.round(row.mean*d);
  const lo=(2*m-1)*n*den, hi=(2*m+1)*n*den, u=2*d*num;
  const integers=[], closed=[];
  for(let s=Math.floor(lo/u); s<=Math.ceil(hi/u);s++){
    if(lo<=s*u&&s*u<hi)integers.push(s);
    if(lo<=s*u&&s*u<=hi)closed.push(s);
  }
  return {n,lo:lo/u,hi:hi/u,integers,closed};
}
function sqs(row,n,s){
  const h=0.5*10**(-row.sd_digits);
  const lo=(n-1)*((row.sd-h)/k)**2+s*s/n;
  const hi=(n-1)*((row.sd+h)/k)**2+s*s/n;
  const moments=[];
  for(let q=Math.ceil(lo);q<hi;q++)if((q-s)%2===0)moments.push(q);
  return {lo,hi,moments};
}
const all=a.overall_print, full=[all,...a.strata].map(row=>({stage:row.stage??'all',...sums(row,row.n)}));
const matches=[];
const marginal=[];
function combine(i,rows){
  if(i===a.strata.length){
    const n=rows.reduce((s,x)=>s+x.n,0),total=rows.reduce((s,x)=>s+x.s,0);
    if(n<all.n-a.share_condition.max_total_lost_to_grid||!sums(all,n).integers.includes(total))return;
    marginal.push({n,total,stage_n:rows.map(x=>x.n),stage_S:rows.map(x=>x.s)});
    let qs=[0];
    for(const x of rows)qs=qs.flatMap(q=>x.q.moments.map(add=>q+add));
    for(const q of qs) {
      const sd=k*Math.sqrt((q-total*total/n)/(n-1));
      if(Math.abs(sd-all.sd)>=0.5*10**(-all.sd_digits))continue;
      matches.push({n,total,stage_n:rows.map(x=>x.n),stage_S:rows.map(x=>x.s),stage_Q_candidates:rows.map(x=>x.q),total_Q:q,recomputed_mean:k*total/n,pooled_sample_sd:sd});
    }
    return;
  }
  const row=a.strata[i];
  for(let n=row.n-a.share_condition.max_total_lost_to_grid;n<=row.n;n++){
    for(const s of sums(row,n).integers)combine(i+1,[...rows,{n,s,q:sqs(row,n,s)}]);
  }
}
combine(0,[]);
const p=a.group_rate_pct.map(value=>{
 const d=10**a.group_rate_pct_digits, milli=Math.round(value*d), candidates=[];
 for(let n=1;n<=all.n;n++)for(let count=0;count<=n;count++)if((2*milli-1)*n<=200*d*count&&200*d*count<(2*milli+1)*n)candidates.push({count,n,percent:100*count/n});
 return {value,candidates};
});
console.log(JSON.stringify({full,mean_matches:marginal,mean_and_sample_sd_matches:matches,rate_candidates:p},null,2));
