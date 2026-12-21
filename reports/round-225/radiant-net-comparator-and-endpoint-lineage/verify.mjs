import { readFileSync } from "node:fs";
const inputs=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const compute=(s)=>{
 const round=(x,d=8)=>Number(x.toFixed(d));
 const sum=a=>a.reduce((x,y)=>x+y,0);
 const intersection=(a,b)=>a.filter(x=>b.includes(x));
 const R=s.r4,C=s.cooperate,T=s.r2,G=s.caca;
 return {
  cooperate2:{published_control_extra:G.cooperateControl.filter(x=>!C.arms[1].includes(x)),shared_arm_component:intersection(C.arms[0],C.arms[1]),randomized_total:sum(C.randomized),adult_age_total:sum([C.ages18to64,C.ages65to84]),recorded_minors:C.minors,median_pfs_months_difference:round(C.pfs.medians[0]-C.pfs.medians[1]),cited_cooperate_record_count:G.citationTrials.filter(x=>x[1]==="COOPERATE-2").length},
  radiant2:{shared_arm_component:intersection(T.arms[0],T.arms[1]),randomized_total:sum(T.randomized),one_sided_p_minus_boundary:round(T.pfs.p-T.pfs.threshold),meets_prespecified_boundary:T.pfs.p<=T.pfs.threshold,lung_exploratory_total:sum(T.lung.n),colorectal_posthoc_total:sum(T.colon.n),colorectal_pfs_exact_match:G.r2ColonPfs.every((x,i)=>x===T.colon.medians[i]),final_os_ci_contains_1:T.finalOs.ci[0]<=1 && 1<=T.finalOs.ci[1]},
  radiant4:{randomized_total:sum(R.randomized),pfs_medians_match_guideline:G.r4Pfs.every((x,i)=>x===R.pfs.medians[i]),progression_plus_death_in_each_arm:R.pfs.progression.map((x,i)=>x+R.pfs.death[i]),composite_events_match:R.pfs.progression.every((x,i)=>x+R.pfs.death[i]===R.pfs.events[i]),pfs_composite_hazard_percent_reduction:round(100*(1-R.pfs.hr)), pfs_median_difference_months:round(R.pfs.medians[0]-R.pfs.medians[1]),interim_os_p_divided_by_boundary:round(R.interim.p/R.interim.threshold),interim_os_p_meets_boundary:R.interim.p<=R.interim.threshold,interim_ci_contains_1:R.interim.ci[0]<=1 && 1<=R.interim.ci[1],final_os_ci_contains_1:R.finalOs.ci[0]<=1 && 1<=R.finalOs.ci[1],early_chinese_p_operator:R.cnFirst.pPrinted[0],later_chinese_p_operator:R.cnSecond.pPrinted[0],observed_min_age_minus_design_min: R.ageEnrolledMin-R.ageEligMin}
 };
};
const payload=JSON.stringify(compute(inputs),null,2)+"\n";
if(process.argv.includes("--check")){
  const reference=readFileSync(new URL("./results.json",import.meta.url),"utf8");
  if(payload!==reference)throw new Error("results.json mismatch");
}
process.stdout.write(payload);
