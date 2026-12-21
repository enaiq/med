"use strict";
const fs=require("node:fs"),path=require("node:path");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const r=a.wenzhou,N=r.n,xw=.0005,percentw=.05;
const round=(x,k)=>Number(x.toFixed(k)), o=x=>round(x,12);
const near=(x,y,w)=>x>=y-w-1e-12&&x<=y+w+1e-12;
function twoSidedNormal(z) {
  const u=Math.abs(z)/Math.SQRT2;let x=u,s=u;
  for(let j=1;j<60;j++){x*=-u*u/j;s+=x/(2*j+1);if(Math.abs(x)<1e-16)break;}
  return 1-2/Math.sqrt(Math.PI)*s;
}
function zForP(p){
  let lo=0,hi=1;for(let i=0;i<70;i++){
    const z=(lo+hi)/2;if(twoSidedNormal(z)>p)lo=z;else hi=z;
  }return (lo+hi)/2;
}
function countFromPercent(p){
  return Array.from({length:N+1},(_,i)=>i).filter(i=>near(100*i/N,p,percentw));
}
const counts={FP:countFromPercent(r.FP_percent),EFS:countFromPercent(r.efs.prevalence_percent),GFI:countFromPercent(r.gfi.prevalence_percent)};
if(!Object.values(counts).every(x=>x.length===1))throw Error("prevalence denominators");
const positives=counts.FP[0];
function kappaModels(pred,a){
  const observed=[];
  const chance=(positives*pred+(N-positives)*(N-pred))/(N*N);
  for(let tp=Math.max(0,positives+pred-N);tp<=Math.min(positives,pred);tp++){
    const tn=N-positives-pred+tp,acc=(tp+tn)/N,k=(acc-chance)/(1-chance);
    if(near(k,a.kappa,xw))observed.push({true_positive_count:tp,kappa:o(k),sensitivity:o(tp/positives),ordinary_accuracy:o(acc),
      same_printed_accuracy_numeric:near(100*acc,a.bayes_cross_val_accuracy_percent,percentw)});
  }return observed;
}
const outcome={
  p_of_printed_z:o(twoSidedNormal(r.area_test_z)),
  p_window_from_rounded_z:[o(twoSidedNormal(r.area_test_z+xw)),o(twoSidedNormal(r.area_test_z-xw))],
  absolute_z_for_printed_p:o(zForP(r.area_test_p)),
  z_bounds_for_rounded_printed_P:[o(zForP(r.area_test_p+xw)),o(zForP(r.area_test_p-xw))],
  area_difference_from_centers:round(r.efs.auc-r.gfi.auc,3),
  prevalence_counts:counts,
  screen_vs_roc:{},
  independent_Shanghai_EFS_prevalence_percent:o(100*a.shanghai_context.efs_positive/a.shanghai_context.analysis_n)
};
for(const [name,v] of [["EFS",r.efs],["GFI",r.gfi]]) {
  const k=kappaModels(counts[name][0],v),targets=[];
  for(let tp=0;tp<=positives;tp++)if(near(tp/positives,v.roc_sensitivity,xw))targets.push(tp);
  outcome.screen_vs_roc[name]={kappa_screen_candidates:k,ROC_true_positive_candidates_if_same_reference_denominator:targets,
      shares_candidate:k.some(a=>targets.includes(a.true_positive_count))};
}
const s=outcome.screen_vs_roc;if(outcome.p_window_from_rounded_z[0]<=r.area_test_p+xw||
  outcome.area_difference_from_centers!==r.area_difference||!s.EFS.shares_candidate||s.GFI.shares_candidate||
  s.EFS.kappa_screen_candidates.length!==1||s.GFI.kappa_screen_candidates.length!==1||
  s.GFI.kappa_screen_candidates[0].true_positive_count!==55||s.GFI.ROC_true_positive_candidates_if_same_reference_denominator[0]!==49||
  round(outcome.independent_Shanghai_EFS_prevalence_percent,1)!==a.shanghai_context.reported_efs_percent)
  throw Error("expected arithmetic checks failed");
console.log(JSON.stringify(outcome,null,2));
