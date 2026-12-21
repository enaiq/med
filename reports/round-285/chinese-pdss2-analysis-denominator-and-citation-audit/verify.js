'use strict';
const fs=require('node:fs');
const path=require('node:path');
const a=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const d=a.presentation, pc=(a,b)=>100*a/b, dec=(x,d)=>Math.round(x*10**d)/10**d;
const denominators=[d.consent_denominator_in_same_sentence,d.enrolled];
const sample_share=denominators.map(n=>({n,count:d.all_analysis,percent:pc(d.all_analysis,n),one_decimal:dec(pc(d.all_analysis,n),1)}));
const prevalence=[];
const n=d.scale_complete,m=Math.round(100*d.printed_endpoint_percent);
for(let k=0;k<=n;k++) {
  if((2*m-1)*n<=20000*k&&20000*k<(2*m+1)*n){
    const p=k/n,se=Math.sqrt(p*(1-p)/n), wald=[100*(p-1.96*se),100*(p+1.96*se)];
    prevalence.push({n,k,percent:100*p,wald_percent:wald,display_two:wald.map(x=>dec(x,2))});
  }
}
console.log(JSON.stringify({sample_share,flow:{enrolled_minus_excluded:d.enrolled-d.explicit_exclusions,listed_all_analysis:d.all_analysis,complete_with_score:d.scale_complete},prevalence,citation:a.citation},null,2));
