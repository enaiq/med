"use strict";
function check(e) {
  const valDiff = (x, y) => Number((x - y).toFixed(1));
  const cur = e.chinese, prior = e.prior_review, orig = e.author_versions;
  const keys = ["randomized", "median_pfs_months", "median_os_months"];
  const cells = keys.flatMap((k) => cur[k].map((v, i) => v === prior[k][i]));
  const r = {
    randomized_total: e.trial.randomized.reduce((a, b) => a + b, 0),
    reviewed_table_cells_matching: cells.filter(Boolean).length,
    reviewed_table_cells_checked: cells.length,
    early_pfs_match: cur.median_pfs_months.every((v, i) => v === orig[0].median_pfs_months[i]),
    official_interim_os_match: e.official_independent.median_os_months.every((v, i) => v === orig[1].median_os_months[i]),
    interim_control_os_minus_chinese: valDiff(orig[1].median_os_months[1], cur.median_os_months[1]),
    median_os_subtractions: [cur, orig[1], orig[2]].map((o) => valDiff(...o.median_os_months))
  };
  if (r.randomized_total !== 929 || r.reviewed_table_cells_matching !== 6 || r.reviewed_table_cells_checked !== 6 ||
      !r.early_pfs_match || !r.official_interim_os_match || r.interim_control_os_minus_chinese !== 15.7 ||
      r.median_os_subtractions.join("/") !== "23.3/7.6/9")
    throw new Error("ENDEAVOR published cross-check failed");
  return r;
}
if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"))), null, 2));
}
