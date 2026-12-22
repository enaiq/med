"use strict";

function verifyMarianne(e) {
  const assert = (condition, msg) => { if (!condition) throw new Error(msg); };
  const a = e.check.domestic, b = e.check.direct_primary;
  const equal = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  const accepts = { "=": (n, t) => n === t, ">=": (n, t) => n >= t };
  assert(a.relation === "=" && b.relation === ">=", "grade labels");
  assert(a.boundary_grade === b.boundary_grade && b.boundary_grade === 3, "boundary");
  assert(accepts[a.relation](3, 3) && accepts[b.relation](3, 3), "shared grade 3");
  assert(!accepts[a.relation](4, 3) && accepts[b.relation](4, 3), "distinct grade 4 membership");
  assert(equal(a.percentage_tenths_by_arm, [541, 454, 462]), "printed values");
  assert(equal(a.percentage_tenths_by_arm, b.percentage_tenths_by_arm), "matched values");
  assert(equal(a.pfs_median_months_by_arm, b.pfs_median_months_by_arm), "same-arm PFS check");
  const n = e.trial.randomized_counts.reduce((x, y) => x + y, 0);
  assert(n === e.trial.total_randomized && n === 1095, "randomized totals");
  return "Grade =3 vs >=3: identical printed rates 54.1%, 45.4%, 46.2%; randomized n=1095.";
}

if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  const evidence = JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"));
  console.log(verifyMarianne(evidence));
}
