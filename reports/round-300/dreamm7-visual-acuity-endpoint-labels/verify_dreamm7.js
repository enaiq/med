"use strict";
function check(evidence) {
  const x = evidence.compare.uk;
  const p = evidence.compare.first_party_2024;
  const c = evidence.china_statement;
  const trial = evidence.compare.extended;
  const rate = (n,d) => 100*n/d;
  const facts = {
    same_comparison_denominator: x.first_decline_analysis_group === c.same_section_focused_count[1] &&
      p.first_decline_analysis_group === x.first_decline_analysis_group &&
      c.earlier_case_count[0] === x.first_decline_analysis_group &&
      c.earlier_case_count[1] === trial.groups_in_safety_population[0],
    same_published_counts: p.first_improvement_n === x.first_improvement_n &&
      p.baseline_standard_recovery_n === x.baseline_standard_recovery_n &&
      c.same_section_focused_count[0] === x.first_improvement_n,
    distinct_published_labels: x.endpoint_label_a !== x.endpoint_label_b,
    printed_rounding_matches: Math.round(rate(x.first_improvement_n,x.first_decline_analysis_group)) === x.first_improvement_percent_printed &&
      Math.round(rate(x.baseline_standard_recovery_n,x.first_decline_analysis_group)) === x.baseline_standard_recovery_percent_printed &&
      c.summary_percent === x.first_improvement_percent_printed
  };
  if (Object.values(facts).some(v => !v)) throw new Error(JSON.stringify(facts));
  return {facts, improvement_pct:rate(x.first_improvement_n,x.first_decline_analysis_group),
    baseline_standard_recovery_pct:rate(x.baseline_standard_recovery_n,x.first_decline_analysis_group),
    difference_in_published_counts:x.first_improvement_n-x.baseline_standard_recovery_n};
}
if (typeof require !== "undefined" && typeof module !== "undefined" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
