"use strict";

function verifyMonaleesa2(e) {
  const assert = (v, label) => { if (!v) throw new Error(label); };
  const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  const {domestic: d, pfs_update_2018: p, os_final_2022: o} = e.findings;
  const hundredths = n => Math.round(n / 10);
  assert(same(d.median_pfs_tenths_months, p.median_pfs_tenths_months), "PFS medians");
  assert(hundredths(p.pfs_hr_thousandths) === hundredths(d.pfs_hr_thousandths), "rounded point estimate");
  assert(same(p.pfs_ci95_thousandths.map(hundredths), [46, 70]), "author rounded limits");
  assert(same(d.pfs_ci95_thousandths.map(hundredths), [45, 60]), "table limits");
  const upperGap = p.pfs_ci95_thousandths[1] - d.pfs_ci95_thousandths[1];
  assert(upperGap === 104, "upper-limit difference in per-thousand units");
  assert(same(d.median_os_tenths_months, o.median_os_tenths_months), "OS medians");
  assert(d.os_hr_thousandths === o.os_hr_thousandths && same(d.os_ci95_thousandths, o.os_ci95_thousandths), "OS crosscheck");
  assert(e.trial.n_randomized_by_arm.reduce((x, y) => x + y, 0) === e.trial.n_randomized, "total");
  return "PFS interval: table [0.45, 0.60] vs source [0.457, 0.704] -> [0.46, 0.70]; upper gap 0.104; OS fields match.";
}

if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  const evidence = JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"));
  console.log(verifyMonaleesa2(evidence));
}
