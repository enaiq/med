"use strict";
function check(e) {
  const f=e.formal_reports;
  const eligible=e.application.labeled_population.reduce((a,b)=>a+b,0);
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const result={
    registry:e.trial.registry,
    total_from_arms:eligible,
    arm_counts_match_all_reports:f.every(a=>same(a.randomized,e.application.labeled_population)&&a.total===eligible),
    arm_labels_match_all_reports:f.every(a=>same(a.group_names,e.application.group_names)),
    submitted_phase:e.application.printed_phase,
    author_phases:f.map(a=>a.phase),
    domestic_journal_control_phase:e.domestic_peer_reviewed_control.phase
  };
  if(eligible!==e.trial.total||eligible!==e.application.total||!result.arm_counts_match_all_reports||
     !result.arm_labels_match_all_reports||result.submitted_phase!==2||
     result.author_phases.join("/")!=="3/3"||result.domestic_journal_control_phase!==3)
    throw new Error("APOLLO publication cross-check failed");
  return result;
}
if (typeof module!=="undefined" && typeof require==="function" && require.main===module) {
  const fs=require("node:fs");
  const path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
