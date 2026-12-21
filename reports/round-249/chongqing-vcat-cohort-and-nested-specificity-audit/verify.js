"use strict";
const fs=require("node:fs"),path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const C=I.chongqing, R=C.table3;
function successes(n,p) {
  const lo=(2*p-1)*n, hi=(2*p+1)*n;
  return Array.from({length:n+1},(_,k)=>k).filter(k=>2000*k>=lo && 2000*k<hi);
}
function comparisons(g) {
  return [[g.mci+g.dementia,g.healthy],[g.dementia,g.healthy+g.mci],[g.dementia,g.mci]].map(([n,m],i)=>
    ({positive:n,negative:m,sensitivity:R[i].sensitivity_milli,specificity:R[i].specificity_milli,
      true_positives:successes(n,R[i].sensitivity_milli),true_negatives:successes(m,R[i].specificity_milli)}));
}
function partitions(N) {
 const out=[];
 for(let healthy=1;healthy<N-1;healthy++){
   if(!successes(healthy,R[0].specificity_milli).length)continue;
   for(let mci=1;mci<N-healthy;mci++){
      const g={healthy,mci,dementia:N-healthy-mci};
      if(comparisons(g).every(v=>v.true_positives.length&&v.true_negatives.length))out.push(g);
   }
 }
 return out;
}
function sumWindow(p,n) {
  const lo=(2*p-1)*n,hi=(2*p+1)*n;
  return {lower_inclusive:lo/200,upper_exclusive:hi/200,
     compatible_sums:Array.from({length:Math.max(0,Math.ceil(hi/200)-Math.ceil(lo/200))},(_,k)=>k+Math.ceil(lo/200))};
}
const G=C.groups_abstract_methods,H=C.groups_table1_caption;
const k=Object.keys(G), N=C.nested_comparison;
const t1=successes(G.healthy+G.mci,N.table_mixed_specificity_milli),
      p1=successes(G.healthy+G.mci,N.prose_mixed_specificity_milli),
      z=successes(G.mci,N.mci_only_specificity_milli);
const O={
 compared_group_totals:[Object.values(G).reduce((a,b)=>a+b,0),Object.values(H).reduce((a,b)=>a+b,0)],
 rate_integer_counts_by_printed_grouping:{abstract_methods:comparisons(G),table1_and_caption:comparisons(H)},
 partitions_with_all_six_rates_at_134:partitions(134),partitions_with_all_six_rates_at_107:partitions(107),
 mean_group_total_windows:k.map(s=>({stratum:s,abstract_methods:sumWindow(C.table1_vcat_mean_hundredths[s],G[s]),table_header:sumWindow(C.table1_vcat_mean_hundredths[s],H[s])})),
 specificity_at_matched_cutoff:{table_mixed_tn:t1,prose_mixed_tn:p1,mci_only_tn:z,implied_healthy_tn_table:t1.map(n=>n-z[0]),implied_healthy_tn_prose:p1.map(n=>n-z[0]),healthy_count:G.healthy},
 exact_country_auc_match_by_measure:Object.fromEntries(Object.keys(C.auc_vs_healthy).map(k=>[k,C.auc_vs_healthy[k]===I.multinational_conference.china_auc_vs_healthy[k]]))
};
if(O.partitions_with_all_six_rates_at_107.length||O.partitions_with_all_six_rates_at_134.length!==1||
 JSON.stringify(O.partitions_with_all_six_rates_at_134[0])!==JSON.stringify(G)||
 O.specificity_at_matched_cutoff.implied_healthy_tn_prose[0]!==56||
 O.specificity_at_matched_cutoff.implied_healthy_tn_table[0]!==48||
 !Object.values(O.exact_country_auc_match_by_measure).every(Boolean))throw Error("printed checkpoints");
console.log(JSON.stringify(O,null,2));
