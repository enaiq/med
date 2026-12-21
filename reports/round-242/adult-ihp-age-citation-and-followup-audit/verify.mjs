// node verify.mjs — only public aggregate clinical data.
const p={total:48,ihp:32,active:16,followupRelapses:[3,1],followupImproved:[8,4],
  all_headache_counts:[30,7,3,3,1],ihp_headache:30,preprint_ihp_cranial_deficit:17};
const sum=x=>x.reduce((a,b)=>a+b,0);
const pct=(x,n)=>+(100*x/n).toFixed(9);
const out={
 citations:[
 {version:"preprint",age_sentence_direct:[2,5],next_reference_to_yale:6},
 {version:"journal",age_sentence_direct:[2,5],next_reference_to_yale:6}
 ],
 ages:[
 {role:"Xiangya all HP at symptom onset",n:48,mean:50,sd:12},
 {role:"same Xiangya project IHP at presentation in preprint",n:32,mean:49.4,sd:11.9},
 {role:"Japan all HP at onset",n:159,mean:58.3,sd:15.8},
 {role:"Yale idiopathic subgroup reported age",mean:68,sd:10}
 ],
 control:{ihp_share_pct:pct(p.ihp,p.total),idiopathic_headache_pct:pct(p.ihp_headache,p.ihp),
   whole_cohort_headache_pct:pct(sum(p.all_headache_counts),p.total),
   preprint_ihp_cranial_deficits_pct:pct(p.preprint_ihp_cranial_deficit,p.ihp)},
 followup:{idiopathic_n:p.ihp,active_n:p.active,active_pct:pct(p.active,p.ihp),
   reported_outcome_stratum_totals:p.followupRelapses.map((v,i)=>v+p.followupImproved[i]),
   observed_relapses_sum_if_disjoint:sum(p.followupRelapses),
   relapse_pct_of_active_if_disjoint:pct(sum(p.followupRelapses),p.active)}
};
if(Math.round(out.control.ihp_share_pct)!==67||
 Math.round(out.control.idiopathic_headache_pct)!==94||
 Math.round(out.control.whole_cohort_headache_pct)!==92||
 sum(out.followup.reported_outcome_stratum_totals)!==p.active||
 out.followup.relapse_pct_of_active_if_disjoint!==25)throw Error("aggregate checks");
console.log(JSON.stringify(out,null,2));
