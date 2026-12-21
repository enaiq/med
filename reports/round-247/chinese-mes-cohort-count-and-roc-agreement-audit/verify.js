"use strict";
const fs=require("node:fs"),path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const asPrinted=(x)=>{
 if(!/^0\.\d+$/.test(x))throw Error("expected printed fraction");
 const s=x.split(".")[1];return {a:Number(s),k:10**s.length};
};
const roundRat=(a,b,k)=>Math.floor((2*a*k+b)/(2*b));
function range(s,n){
 const {a,k}=asPrinted(s),lo=(2*a-1)*n,hi=(2*a+1)*n,b=2*k;
 return {lower_inclusive:lo/b,upper_exclusive:hi/b,
 compatible_counts:Array.from({length:n+1},(_,x)=>x).filter(x=>x*b>=lo&&x*b<hi)};
}
const rnd=v=>Number(v.toFixed(12));
const rows=I.main.rows.map(e=>{
 const n=e.positive_n+e.negative_n;
 const p=range(e.sensitivity,e.positive_n),q=range(e.specificity,e.negative_n);
 const got=p.compatible_counts.flatMap(a=>q.compatible_counts.map(b=>({tp:a,tn:b,correct_count:a+b,accuracy_percent:roundRat(a+b,n,100)})));
 const goal=100*Number(e.correct_classification);
 const lo=(p.lower_inclusive+q.lower_inclusive)/n,hi=(p.upper_exclusive+q.upper_exclusive)/n;
 return {printed:e,n,true_positive_window:p,true_negative_window:q,
  continuous_weighted_accuracy_range:[rnd(lo),rnd(hi)],
  accuracy_count_candidates_from_both_rates:got,
  integer_accuracy_matches:got.filter(x=>x.accuracy_percent===goal).length};
});
const c=I.main.groups_in_abstract_and_methods, sum=Object.values(c).reduce((a,b)=>a+b,0), a=rows[0];
const out={recruitment:{printed:I.main.recruited_printed,reported_group_sum:sum,difference:I.main.recruited_printed-sum,amci_group_sum:c.amci_single_domain+c.amci_multiple_domain},rows,
 single_domain_mes_other_accuracy_conventions:{
  equal_group_balanced_displayed_rate:rnd((Number(a.printed.sensitivity)+Number(a.printed.specificity))/2),
  truncating_the_continuous_weighted_percent_bounds:[Math.floor(a.continuous_weighted_accuracy_range[0]*100),Math.floor(a.continuous_weighted_accuracy_range[1]*100)]
 }};
if(out.recruitment.difference!==60||
 rows.map(r=>r.integer_accuracy_matches).join(",")!=="0,0,0,1,4,1"||
 rows[2].accuracy_count_candidates_from_both_rates.length!==4||
 a.continuous_weighted_accuracy_range[0]<=0.815)throw Error("numeric checkpoints");
console.log(JSON.stringify(out,null,2));
