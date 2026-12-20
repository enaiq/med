"use strict";
// node verify.cjs | diff - results.json
const d=require("./counts.json");
function verify(d) {
 const metrics=d.rows.map(([group,p,n,tp,tn,printed])=>{
   const se=tp/p, sp=tn/n, ppv=tp/(tp+n-tn), npv=tn/(tn+p-tp);
   const raw=[100*se,100*sp,100*ppv,100*npv,se/(1-sp),(1-se)/sp];
   const result=raw.map((v,i)=>Number(v.toFixed(i<4?1:2)));
   if(result.some((v,i)=>v!==printed[i])) throw Error(group+': '+result);
   return {group,TP:tp,FP:n-tn,FN:p-tp,TN:tn,result};
 });
 const auc=d.auc.map(([group,n1,a1,n2,a2,printed])=>{
   const weighted=(n1*a1+n2*a2)/(n1+n2);
   if(Number(weighted.toFixed(2))!==printed) throw Error(group);
   return {group, weighted, displayed:printed};
 });
 if(metrics[1].TN!==metrics[3].TN+metrics[4].TN||metrics[6].TN!==metrics[8].TN+metrics[9].TN)throw Error("Nested denominators");
 return {metric_cells_checked:metrics.length*6,metrics,auc};
}
console.log(JSON.stringify(verify(d),null,2));
