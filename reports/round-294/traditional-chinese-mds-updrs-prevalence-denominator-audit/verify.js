/* Exact integer enumeration of same-denominator and separate-denominator possibilities. */
"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const R=x.selected_public_aggregate_rates_x10;
function candidates(n,p,closed=false){
 const min=(2*p-1)*n,max=(2*p+1)*n, ans=[];
 for(let k=0;k<=n;k++){const z=2000*k;if(min<=z&&(closed?z<=max:z<max))ans.push(k);}
 return ans;
}
const normal=[],closed=[];
for(let n=1;n<=x.chinese_group_cap;n++){
 if(R.every(p=>candidates(n,p).length>0))normal.push(n);
 if(R.every(p=>candidates(n,p,true).length>0))closed.push(n);
}
const sample=x.example_arithmetic_separate_denominators.map(({k,n},j)=>({field:x.field_aliases[j],k,n,ordinary_match:candidates(n,R[j]).includes(k),percent:100*k/n}));
if(normal.length||closed.length||!sample.every(u=>u.ordinary_match))throw Error("Grid or compatible separate-denominator controls failed.");
console.log(JSON.stringify({common_n_search_inclusive:[1,x.chinese_group_cap],common_n_ordinary:normal,common_n_conservative_closed_bounds:closed,one_arithmetic_example_per_field:sample,kept_separate_CFA_n:x.part_I_CFA_n_separate_role},null,2));
