"use strict";
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const {meta_2023:m,sung_2012:s}=JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const sum=v=>v.reduce((a,b)=>a+b,0);
const nComplete=sum(s.each_complete_n);
function pairs(p,highest) {
 const q=Math.round(p*10), out=[];
 for(let n=1;n<=highest;n++)for(let k=0;k<=n;k++){
  if(2*Math.abs(1000*k-q*n)<=n)out.push([k,n]);
 }
 return out;
}
const counts=m.study_rows_by_reference.map(({reference,printed_n})=>({reference,total:sum(printed_n)}));
console.log(JSON.stringify({
 meta_number_of_table_rows:counts.length,
 meta_table_row_counts:counts,
 meta_table_printed_n_sum:sum(counts.map(o=>o.total)),
 meta_text_minus_table:m.participants_stated-sum(counts.map(o=>o.total)),
 complete_size_check:nComplete,
 demographic_checks:s.published_demographics_pct.map(([p,label])=>{
  const c=pairs(p,100);
  return{label,p,same_complete_n:nComplete,compatible_at_complete_n:c.filter(x=>x[1]===nComplete),compatible_up_to_randomized_n:c.filter(x=>x[1]<=s.published_initial_total),first_example:c[0]};
 })
},null,2));
