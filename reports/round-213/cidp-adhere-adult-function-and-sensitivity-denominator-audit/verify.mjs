// All inputs are publicly printed group aggregates. No participant-level data.
const precision=x=>Number(x.toPrecision(12));
const cache=new Map();
function chooseLog(n){
 if(!cache.has(n)){
   const a=[0];
   for(let k=1;k<=n;k++)a.push(a[k-1]+Math.log(n-k+1)-Math.log(k));
   cache.set(n,a);
 }
 return cache.get(n);
}
function rangeProbability(n,start,end,p){
 if (p===0) return start===0?1:0;
 if (p===1) return end===n?1:0;
 const logp=Math.log(p),log1mp=Math.log1p(-p),logs=chooseLog(n);
 let sum=0;
 for(let k=start;k<=end;k++)sum+=Math.exp(logs[k]+k*logp+(n-k)*log1mp);
 return sum;
}
function solveTail(fn,increasing){
 let a=0,b=1;
 for(let i=0;i<70;i++){
  const m=(a+b)/2;
  if((fn(m)<.025)===increasing)a=m; else b=m;
 }
 return(a+b)/2;
}
function exact(k,n){
 return [k===0?0:solveTail(p=>rangeProbability(n,k,n,p),true),
         k===n?1:solveTail(p=>rangeProbability(n,0,k,p),false)];
}
function read(k,n){
 return {events:k,denominator:n,percentage:precision(100*k/n),CI95_pct:exact(k,n).map(x=>precision(100*x))};
}
function match1(q,dp){return Math.abs(10*q-dp)<.5000000001;}
const ordinaryRows=[
 ["China stage A all",45,58,776,647,875],
 ["China subgroup 1",19,22,864,651,971],
 ["China subgroup 2",14,19,737,488,909],
 ["China subgroup 3",12,17,706,440,897]
].map(([label,k,n,p,lo,hi])=>{
  const r=read(k,n);
  const fits=match1(r.percentage,p)&&match1(r.CI95_pct[0],lo)&&match1(r.CI95_pct[1],hi);
  return {label,...r,printed_tenths:[p,lo,hi],reproduces_all_three_precision:fits};
});
const p=789, lo=661, hi=886;
const sensitivity=[];
for(let n=1;n<=58;n++)for(let k=0;k<=n;k++){
 if((2*p-1)*n<=2000*k&&2000*k<(2*p+1)*n){
   const r=read(k,n);
   sensitivity.push({...r,both_printed_CI_ends_fit:match1(r.CI95_pct[0],lo)&&match1(r.CI95_pct[1],hi)});
 }
}
const status={
 China_stage_A_enrolled:58,China_Stage_A_confirmed_ECI:45,
 China_not_advanced_from_Stage_A:11,China_ongoing_Stage_A_at_event_88:2,
 China_stage_B_randomized:[21,26],China_stage_B_total:47,
 China_stage_B_minus_stage_A_confirmed:2,
 extension_from_ongoing_Stage_A:2,extension_from_Stage_B_ongoing:[10,10],
 extension_from_Stage_B_completed:[9,15],extension_total:46,
 global_stage_A_enrolled:322,global_Stage_A_confirmed_ECI:214,global_stage_B_randomized:221
};
const deterioration={
 trial_arm_labels:["assigned trial intervention","assigned placebo"],
 primary_aINCAT_count_based:[read(6,21),read(16,26)],
 primary_crude_absolute_rate_difference_percentage_points:precision(100*(6/21-16/26)),
 distinct_secondary_I_RODS_progression_count_based:[read(1,21),read(14,26)],
 published_primary_aINCAT_HR_and_95_CI:[.313,.109,.905],
 published_secondary_I_RODS_progression_HR_and_95_CI:[.059,.008,.455]
};
if(!ordinaryRows.every(r=>r.reproduces_all_three_precision)||
   sensitivity.length!==3||sensitivity.filter(r=>r.both_printed_CI_ends_fit).length!==1||
   !sensitivity.some(r=>r.denominator===57&&r.events===45&&r.both_printed_CI_ends_fit)||
   sensitivity.some(r=>r.denominator===56)||
   status.China_stage_B_randomized.reduce((a,b)=>a+b)!==status.China_stage_A_enrolled-status.China_not_advanced_from_Stage_A||
   status.extension_from_ongoing_Stage_A+status.extension_from_Stage_B_ongoing.reduce((a,b)=>a+b)+status.extension_from_Stage_B_completed.reduce((a,b)=>a+b)!==status.extension_total)
 throw Error("Public aggregate check failed.");
console.log(JSON.stringify({
  protocol:"NCT04281472",publication:"10.3988/jcn.2025.0247",
  patient_flow_aggregate:status,
  Clopper_Pearson_positive_controls:ordinaryRows,
  sensitivity_78_9_pct:{candidates_at_most_58:sensitivity,outputs_if_input_denominator_is_56:[read(44,56),read(45,56)]},
  functional_endpoints:deterioration
},null,2));
