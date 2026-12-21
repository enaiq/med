// Node.js 18+。只取同目录公开聚合输入。
"use strict";
const fs=require("node:fs"),p=require("node:path");
const x=JSON.parse(fs.readFileSync(p.join(__dirname,"inputs.json"),"utf8"));
const c=x.chinese_memory_clinics,a=x.original_mayo_composite_abstract;
const r=(z,d=9)=>Number(z.toFixed(d));
const must=(ok,name)=>{if(!ok) throw new Error(name);};
const pr=(k,n)=>100*k/n;
const w=(v,d)=>[v-.5*10**(-d),v+.5*10**(-d)];
const inside=(z,[l,u])=>z>=l-1e-12&&z<=u+1e-12;
const ints=(n,v,d)=>Array.from({length:n+1},(_,i)=>i).filter(i=>inside(pr(i,n),w(v,d)));
function tab(g,k,den){
 const n=c[den],p=k/n,d=1.959963984540054*Math.sqrt(p*(1-p)/n),pct=pr(k,n);
 const ci=[100*(p-d),100*(p+d)];
 return {label:g,denominator_role:den,num:k,n,percent:r(pct),
         Wald95_percent:ci.map(z=>r(z)),print_1:[pct,...ci].map(z=>r(z,1))};
}
must(c.counts.DLB+c.counts.PDD===c.counts.LBD,"route groups");
const clinics=Object.entries(c.counts).flatMap(([g,k])=>["all_reviewed","diagnosed_dementia"].map(d=>tab(g,k,d)));
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const positives=c.published_values.map(([g,d,...b])=>same(clinics.find(z=>z.label===g&&z.denominator_role===d).print_1,b));
must(positives.every(Boolean),"four domestic percent and interval controls");
const matches=clinics.filter(z=>same(z.print_1,c.discussion_second_DLB_mention.percent_and_ci95));
must(matches.length===1&&matches[0].label==="LBD"&&matches[0].denominator_role==="all_reviewed","same printed triple");
const grid=a.printed_rate_groups.map(([label,n,printed_percent,d])=>{
 const q=w(printed_percent,d);
 return {label,n,printed_percent,rounding_percent_window:q.map(z=>r(z)),
         count_window:q.map(z=>r(z*n/100)),integer_candidates:ints(n,printed_percent,d)};
});
must(same(grid.map(z=>z.integer_candidates),[[44],[],[1]]),"original percentages");
const [p1,p2]=grid,tn=p2.n,d1=p1.integer_candidates[0],fn=p1.n-d1,dp=a.predictive_values_printed_decimals;
const [[ppvL,ppvU],[npvL,npvU]]=a.PPV_NPV_percent_DLB_versus_AD.map(v=>w(v,dp));
const candidates=Array.from({length:tn+1},(_,i)=>({conditional_AD_high:i,percent:pr(i,tn),
 PPV:pr(d1,d1+i),NPV:pr(tn-i,tn-i+fn)}))
 .filter(z=>inside(z.PPV,[ppvL,ppvU])&&inside(z.NPV,[npvL,npvU]))
 .map(z=>Object.fromEntries(Object.entries(z).map(([k,v])=>[k,r(v)])));
must(candidates.length===1&&candidates[0].conditional_AD_high===9,"single conditional predictive candidate");
const neighbours=[8,9].map(k=>({k,n:tn,percent:r(pr(k,tn)),printed_integer:r(pr(k,tn),0)}));
const out={domestic:{denominator_matrix:clinics,four_ordinary_Wald_positive_controls:positives,
 matches_of_the_Discussion_triple:matches},
 original_abstract:{integer_grid:grid,AD_neighbours:neighbours,
 conditional_same_complete_70_70_if_DLB_high_44:candidates}};
console.log(JSON.stringify(out,null,2));
