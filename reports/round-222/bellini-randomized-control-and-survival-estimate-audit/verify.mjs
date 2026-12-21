import fs from "node:fs";
import assert from "node:assert/strict";

function run(v){
 const s=v.early,d=v.domestics,t=v.trial;
 const r=(x)=>Number(x.toFixed(6));
 const [a,b]=t.trialsInArms, [c,e]=s.deaths;
 if(a+b!==291||s.comparator===d.discussionExactComparator||s.OSHR!==d.discussionHR||
    s.OSMedian.join("/")!=="NR/NR"||s.OSHR_CI[0]<=1||t.pfsMonths[1]===d.subgroupPfs[1])
    throw Error("sourced values changed");
 return {
  publication_crosswalk:{
    chinese_comparator:d.discussionExactComparator,early_comparator:s.comparator,
    chinese_associated_wording:d.discussionEstimateLabel,
    early_medians:s.OSMedian,shared_number_labeled_HR:s.OSHR,early_HR_95_CI:s.OSHR_CI,
    guide_direct_trial_reference:d.formalGuidelineRef,
   },
  early_aggregate:{
    pooled_n:a+b,death_counts_by_arm:s.deaths,
    rounded_death_percent_by_arm:[r(100*c/a),r(100*e/b)],
    crude_percentage_point_gap:r(100*(c/a-e/b)),
    crude_risk_ratio:r((c/a)/(e/b)),
    report_time_to_event_HR:s.OSHR
  },
  pfs_context:{
    primary_full_population:{medianMonths:t.pfsMonths,hr:t.pfsHR,ci:t.pfsCI,p:t.pfs_p},
    formal_guide_first_relapse_field:{medianMonths:d.subgroupPfs,hr:d.subgroupHR},
    main_and_named_subgroup_roles_equal:false
  }
 };
}

const v=JSON.parse(fs.readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const out=JSON.stringify(run(v),null,2)+"\n";
if(process.argv.includes("--check"))assert.equal(out,fs.readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(out);
