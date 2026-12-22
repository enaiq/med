"use strict";
function check(e) {
  const c = e.identity_control;
  const src = ["china", "abstract", "body"].map(k => e.sources[k].grade5);
  const percentages = c.events.map((n,i) => Math.round(1000*n/c.arm_n[i])/10);
  const randomized = c.arm_n.reduce((a,b)=>a+b,0);
  const same = (a,b) => JSON.stringify(a) === JSON.stringify(b);
  if (randomized !== c.total_randomized ||
      !same(percentages,c.original_print_pct) || !same(percentages,c.domestic_print_pct) ||
      c.original_print_p !== c.domestic_print_p ||
      e.sources.china.reference.doi !== e.reference.doi ||
      !src.every(row=>row.total===5 && row.subset===2) ||
      src[0].label !== "分配接受研究治疗" ||
      src[1].label !== "assigned" ||
      src[2].label !== "研究者归因于研究治疗") {
    throw new Error("刊载对位校验失败");
  }
  return {randomized, printed_pct:percentages, outcome_p_for_identity:c.original_print_p,
          severity_label_total_and_subset:src.map(({total,subset})=>[total,subset]),
          publication_labels:src.map(x=>x.label)};
}
if (typeof require === "function" && typeof module !== "undefined" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  const data = JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"));
  console.log(JSON.stringify(check(data),null,2));
}
