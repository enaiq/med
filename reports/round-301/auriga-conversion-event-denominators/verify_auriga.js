"use strict";
function check(evidence) {
  const a = evidence.fields.author, c = evidence.fields.cn;
  const same = (x,y) => JSON.stringify(x) === JSON.stringify(y);
  if (!same(a.all_randomized,c.all_randomized) ||
      !same(a.displayed_overall_percent_tenths,c.displayed_overall_percent_tenths) ||
      !same(a.post_conversion_progression_or_death,c.post_conversion_progression_or_death)) {
    throw new Error("The transcribed fields do not match across publications.");
  }
  function possibleCounts(n,tenthsPercent) {
    const out = [];
    for (let count = 0; count <= n; count++) {
      const scaled = 2000 * count;
      if ((2*tenthsPercent-1)*n <= scaled && scaled < (2*tenthsPercent+1)*n) out.push(count);
    }
    return out;
  }
  const rows = evidence.trial.arm_order.map((arm,i) => {
    const total = a.all_randomized[i], tenths = a.displayed_overall_percent_tenths[i];
    const counts=possibleCounts(total,tenths), event_count=a.post_conversion_progression_or_death[i];
    return {arm, randomized:total, percent_published:tenths/10,
      candidate_integer_counts:counts, conditional_event_fraction:event_count,
      count_gap_from_conditional_denominator:counts.length===1?event_count[1]-counts[0]:null};
  });
  if (!same(rows.map(r=>r.candidate_integer_counts),[[60],[29]]) ||
      !same(rows.map(r=>r.count_gap_from_conditional_denominator),[0,1])) {
    throw new Error("The arithmetic does not reproduce the audited published fields.");
  }
  return {rows, two_R_percentages:[100*29/101,100*30/101]};
}
if (typeof require !== "undefined" && typeof module !== "undefined" && require.main === module) {
  const fs=require("node:fs"), path=require("node:path");
  const data=JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"));
  console.log(JSON.stringify(check(data),null,2));
}
