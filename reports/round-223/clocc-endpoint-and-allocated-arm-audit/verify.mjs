import fs from "node:fs";
import assert from "node:assert/strict";

function run(d){
 const c=d.dom2024,m=d.dom2015,e=d.first,f=d.followup;
 const flat = x=>[...x.medians,...x.median95.flat(),x.hr,...x.hr95,x.p];
 const fields=flat(c.reported).map((x,i)=>x===flat(e.pfs)[i]);
 const n=d.trial.randomized.reduce((a,b)=>a+b,0);
 const r=(x)=>Number(x.toFixed(6));
 function dif(x){return r(x[0]-x[1]);}
 if(n!==119||c.label===e.analysisLabel||!fields.every(Boolean)||
   m.captionRoles[0]===d.trial.randomizedRoles[0]||m.refDOI!==e.doi||
   c.refDOI!==f.doi||m.printData.osMedian[0]!==f.osMedian[0])
   throw Error("publication crosswalk mismatch");
 return {
  trial_identity:{total_randomized:n,allocation:d.trial.randomized,registry_minimum_adult_age:d.trial.registeredAge[0],
   original_planned_phase:d.trial.originalDesignPhase,reported_phase:d.trial.publishedPhase},
  chinese_2024_crosswalk:{published_label:c.label,source_label:e.analysisLabel,
   numeric_fields_match:fields.length,source_early_PFS_medians:e.pfs.medians,median_gap_months:dif(e.pfs.medians)},
  chinese_2015_crosswalk:{published_combination_label:m.captionRoles[0],original_combination_role:d.trial.randomizedRoles[0],
   cited_early_DOI:m.refDOI,own_late_OS_median_pair:m.printData.osMedian,early_OS_median_pair:e.osMedian},
  outcome_version_context:{historical_thirty_month_threshold_pct:e.thirtyMonthOSThreshold,
   early_30_month_OS_groups_pct:e.thirtyMonthOS,
   early_combination_30_month_vs_threshold_pp:r(e.thirtyMonthOS[0]-e.thirtyMonthOSThreshold),
   early_two_arm_30_month_OS_gap_pp:dif(e.thirtyMonthOS),
   early_overall_OS_P:e.overallOSP,late_overall_OS_P:f.osP,late_eight_year_OS_pct:f.eightYearOS}
 };
}

const v=JSON.parse(fs.readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const s=JSON.stringify(run(v),null,2)+"\n";
if(process.argv.includes("--check"))assert.equal(s,fs.readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(s);
