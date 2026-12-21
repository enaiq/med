'use strict';
const fs=require('node:fs');
const path=require('node:path');
const a=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const rounded=(x,d)=>Math.round(x*10**d)/10**d;
const twoPlace=(count,n,target)=>{
  const p=Math.round(100*target),twice=20000*count;
  return (2*p-1)*n<=twice&&twice<(2*p+1)*n;
};
const rows=a.strata.map(({categories,count,printed_pct})=>{
  const raw_pct=100*count/a.n;
  return {categories,count,printed_pct,raw_pct,rounded_two:rounded(raw_pct,2),rounded_one:rounded(raw_pct,1),matches_two:twoPlace(count,a.n,printed_pct),difference_pp:raw_pct-printed_pct};
});
const x=rows.find(r=>r.categories==='4');
const t=Math.round(100*x.printed_pct);
const possible_n_range=[Math.floor(20000*x.count/(2*t+1))+1,Math.floor(20000*x.count/(2*t-1))];
const denominator_candidates=[];
for(let n=possible_n_range[0];n<=possible_n_range[1];n++)if(twoPlace(x.count,n,x.printed_pct))denominator_candidates.push(n);
const total_n=rows.reduce((sum,r)=>sum+r.count,0), total_printed_pct=rounded(rows.reduce((sum,r)=>sum+r.printed_pct,0),2);
console.log(JSON.stringify({total_n,total_printed_pct,number_matching_two:rows.filter(r=>r.matches_two).length,rows,category_four_denominator_candidates:denominator_candidates,labels:a.label_pairing},null,2));
