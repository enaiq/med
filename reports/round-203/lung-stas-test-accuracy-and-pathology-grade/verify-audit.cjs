"use strict";

/* Offline arithmetic with the exact published display precision. */
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const data=JSON.parse(readFileSync(join(__dirname,"aggregate-inputs.json"),"utf8"));
function need(test,why){if(!test)throw new Error(why);}
function target(s){need(/^0\.\d{3}$/.test(s),"need three places");return Number(s.replace(".",""));}
function match(k,n,s){const v=target(s);return n>0&&(2*v-1)*n<=2000*k&&2000*k<(2*v+1)*n;}
function metric(k,n,s){return {fraction:k+"/"+n,value:k/n,three_place_match:match(k,n,s)};}
function candidates(row){
  const {positive:p,negative:n,total}=data.sample_counts[row.sample];
  need(p+n===total,"printed total");
  const out=[];
  const keys=["accuracy","sensitivity","specificity","ppv","npv"];
  for(let tp=0;tp<=p;tp++) {
    if(!match(tp,p,row.sensitivity)) continue;
    for(let tn=0;tn<=n;tn++){
      if(!match(tn,n,row.specificity)) continue;
      const fn=p-tp,fp=n-tn;
      const pairs=[[tp+tn,total],[tp,p],[tn,n],[tp,tp+fp],[tn,tn+fn]];
      out.push({TP:tp,FN:fn,TN:tn,FP:fp,
                compared:Object.fromEntries(pairs.map(([k,n],i)=>[keys[i],metric(k,n,row[keys[i]])]))});
    }
  }
  return {row,candidates_by_sensitivity_specificity:out};
}
const a=data.paper_table4_MCS.map(candidates), b=data.paper_table5.map(candidates);
for(const v of [...a,...b]) need(v.candidates_by_sensitivity_specificity.length===1,"must map to one point");
const cc=v=>v.candidates_by_sensitivity_specificity[0];
const m=a.find(x=>x.row.sample==="test"), mt=a.find(x=>x.row.sample==="train");
const h=b.find(x=>x.row.model==="STAS-HYBRID_t10"&&x.row.sample==="test");
const trainMatches=Object.values(cc(mt).compared).filter(r=>r.three_place_match).length;
const table5Matches=b.flatMap(v=>Object.values(cc(v).compared)).filter(r=>r.three_place_match).length;
need(table5Matches===80&&trainMatches===5,"controls");
const matchM=cc(m).compared;
need(matchM.accuracy.fraction==="59/87"&&!matchM.accuracy.three_place_match,"MCS accuracy conditional");
need(matchM.ppv.three_place_match&&matchM.npv.fraction==="26/31","MCS predicted fractions");
need((Math.floor(matchM.npv.value*1000)/1000).toFixed(3)===m.row.npv,"truncation control");
const possible=[]; for(let k=0;k<=87;k++) if(match(k,87,m.row.accuracy)) possible.push(k);
need(possible.length===0,"MCS accuracy integer set");
const groups={};
for(const v of b) {
  const key=[v.row.sample,...["accuracy","sensitivity","specificity","ppv","npv"].map(k=>v.row[k])].join("|");
  (groups[key]??=[]).push({model:v.row.model,AUC:v.row.auc});
}
const repeats=Object.entries(groups).filter(([,v])=>v.length>1);
need(repeats.length===1&&repeats[0][1].map(x=>x.model).join(",")==="STAS-DL_t10,STAS-HYBRID_t15","same operating-point vector");
const best=Object.fromEntries(["test","train"].map(s=>[s,b.filter(v=>v.row.sample===s&&v.row.model.startsWith("STAS-HYBRID")).sort((i,j)=>Number(j.row.auc)-Number(i.row.auc)).map(v=>[v.row.model,v.row.auc])]));
need(best.train[0][0]==="STAS-HYBRID_t5"&&best.test[0][0]==="STAS-HYBRID_t10","different bests");
const original_delta=(target(data.paper_discussion_accuracy_comparison.test.hybrid_t10)-target(data.paper_discussion_accuracy_comparison.test.MCS))/1000;
const delta_tp=cc(h).TP-cc(m).TP, delta_tn=cc(h).TN-cc(m).TN;
need(delta_tp===-13&&delta_tn===15,"test differences");
console.log(JSON.stringify({
 table4_MCS_point_audits:a,table5_point_audits:b,table5_one_point_matches:table5Matches,
 MCS_test_printed_accuracy_possible_correct_counts:possible,
 MCS_test_convexity_Acc_lower_bound_with_print_precision:Number(m.row.specificity)-0.0005,
 discussion:{from_reported_accuracies:original_delta,delta_TP:delta_tp,delta_TN:delta_tn,
             from_reconstructed_accuracies:(delta_tp+delta_tn)/data.sample_counts.test.total,
             AUC_comparison_distinct:data.paper_auc_test_Delong},
 repeats,hybrid_auc_rankings:best
},null,2));
