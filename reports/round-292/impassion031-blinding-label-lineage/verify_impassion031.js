"use strict";

function verifyImpassion031(e) {
  const assert = (value, label) => { if (!value) throw new Error(label); };
  const t = e.trial, a = e.check.china_design, b = e.check.china_comment, s = e.check.author_primary;
  assert(a.section === 5 && b.section === 7 && b.citation === 7, "published locators");
  assert(a.registration === t.nct && a.printed_trial === b.printed_trial, "one trial");
  assert(a.blinding_label !== b.blinding_label, "distinct labels within the same commentary");
  assert(b.blinding_label === s.paper_title_blinding_label && b.blinding_label === s.abstract_blinding_label, "author design label");
  const sum = counts => counts.reduce((x, y) => x + y, 0);
  assert(JSON.stringify(a.randomized_by_arm) === JSON.stringify(s.randomized_by_arm), "arm counts");
  assert(sum(a.randomized_by_arm) === b.randomized_total && sum(s.randomized_by_arm) === t.randomized_total, "both totals");
  assert(b.randomized_total === 333 && s.randomized_total === 333, "common N");
  return "Same IMpassion031: 165 + 168 = 333; domestic section 5 open-label, section 7 and cited author report double-blind.";
}

if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  const evidence = JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"));
  console.log(verifyImpassion031(evidence));
}
