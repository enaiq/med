/* Verify printed aggregate statistics under a specified Pearson-null model. */
"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function simpson(fun,lo,hi,k){
 const h=(hi-lo)/k;
 let s=fun(lo)+fun(hi);
 for(let i=1;i<k;i++)s+=(i%2?4:2)*fun(lo+i*h);
 return s*h/3;
}
function pearsonP(r,n,k=8192){
 const df=n-2,v=Math.abs(r),t=v*Math.sqrt(df/(1-v*v)), theta=Math.atan(t/Math.sqrt(df)), f=u=>Math.cos(u)**(df-1);
 return simpson(f,theta,Math.PI/2,k)/simpson(f,0,Math.PI/2,k);
}
const nMax=x.original.monitoring_participant_caregiver_pairs;
const cHalf=.5*10**(-x.arithmetic_scope.coefficient_places),pHalf=.5*10**(-x.arithmetic_scope.p_places);
const tests=x.original.reported.map(({field,r,p})=>{
 const a=Math.abs(r),rLo=a-cHalf,rHi=a+cHalf,pLo=p-pHalf,pHi=p+pHalf;
 const perN=[];
 for(let n=x.arithmetic_scope.min_n_for_pearson_t;n<=nMax;n++){
  perN.push({n,pmin:pearsonP(rHi,n),pmax:pearsonP(rLo,n)});
 }
 const min=Math.min(...perN.map(q=>q.pmin)), center=pearsonP(a,nMax);
 const possible=perN.filter(q=>q.pmin<=pHi&&q.pmax>=pLo).map(q=>q.n);
 return {field,r_printed:r,p_printed:p,conservative_coefficient_interval_abs:[rLo,rHi],printed_p_window:[pLo,pHi],
         ordinary_two_sided_pearson_p_at_exact_printed_r_and_nMax:center,
         guaranteed_min_p_on_closed_coefficient_range_and_n_le_nMax:min,
         paper_precision_compatible_candidate_n:possible,
         could_display_printed_p_if_truncated_at_exact_r_and_nMax:Math.floor(center*100)/100===p,
         integration_crosscheck_abs_delta:Math.abs(pearsonP(rHi,nMax,4096)-pearsonP(rHi,nMax,8192))};
});
const allChinaNumbersMatch=JSON.stringify(x.adult_china_use.journal)===JSON.stringify(x.adult_china_use.registry_results);
const reviewNumbersMatch=JSON.stringify(x.china_review.transcribed_r_p)===JSON.stringify(x.original.reported.map(z=>[z.r,z.p]));
if(!allChinaNumbersMatch||!reviewNumbersMatch||tests[0].paper_precision_compatible_candidate_n.length<1||tests[1].paper_precision_compatible_candidate_n.length!==0) throw Error("NHQ positive-control or conditional-bound mismatch");
console.log(JSON.stringify({tests,reviewNumbersMatch,china_published_and_registered_n_change_se_agree:allChinaNumbersMatch},null,2));
