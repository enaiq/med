"use strict";
function check(data) {
  const s = data.sources;
  const counts = s.first_report.randomized;
  const n = counts[0];
  // A displayed 0.1-percent bin with ordinary half-up rounding.
  function compatible(displayed, d) {
    const t = Math.round(10*displayed);
    const ans = [];
    for (let k = 0; k <= d; k++) {
      const twice = 2000*k;
      if (twice >= (2*t-1)*d && twice < (2*t+1)*d) ans.push(k);
    }
    return ans;
  }
  const quoted = compatible(s.domestic_consensus.printed_pcr_pct[0],n);
  const original = compatible(s.followup.pcr_pct[0],n);
  const total = counts.reduce((a,b)=>a+b,0);
  const g = s.guideline_evidence, h = s.followup.idfs;
  if (total !== s.domestic_consensus.printed_total ||
      s.domestic_consensus.actual_reference !== s.first_report.doi ||
      s.domestic_real_world_publication.actual_reference !== s.followup.doi ||
      s.domestic_consensus.printed_pcr_pct[1] !== s.followup.pcr_pct[1] ||
      g.n !== n || original.length !== 1 || original[0] !== g.events || quoted.length ||
      h.analysis_set >= total || h.role !== "IDFS事件风险" ||
      !h.components_supported.includes("局部侵袭性复发") ||
      !(h.ci95[0] <= h.stratified_hr && h.stratified_hr <= h.ci95[1] && h.ci95[1] < 1)) {
    throw new Error("刊载输入对位失败");
  }
  return {randomized:total, study_arm:n, pcr_pct:Number((100*g.events/n).toFixed(4)),
          compatible_for_44_6:quoted, compatible_for_44_4:original,
          idfs_evaluable:h.analysis_set, idfs_event_hr:h.stratified_hr, idfs_ci95:h.ci95};
}
if (typeof require === "function" && typeof module !== "undefined" && require.main === module) {
  const fs = require("node:fs");
  const p = require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(p.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
