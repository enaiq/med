"use strict";

function verifyMonaleesa7(e) {
  const assert = (v, l) => { if (!v) throw new Error(l); };
  const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  const sum = arr => arr.reduce((x, y) => x + y, 0);
  const {global: g, china_premenopausal: c} = e.cohorts;
  const {domestic: d, china_author_21MO: m, china_author_formal: f, global_primary_pfs: p, global_extended_os: o} = e.fields;
  assert(g.id !== c.id && g.phase === 3 && c.phase === 2, "distinct randomized trials");
  assert(sum(g.randomized_by_arm) === g.randomized_total && g.randomized_total === d.row_n, "global total");
  assert(sum(c.randomized_by_arm) === c.randomized_total && c.randomized_total === 156, "China total");
  assert(same(d.pfs, m.pfs), "Chinese conference PFS values match exactly");
  assert(same(m.pfs.medians_tenths, f.pfs.medians_tenths), "Chinese final medians");
  const toHundredths = n => Math.round(n / 10);
  assert(toHundredths(m.pfs.hr_thousandths) === f.pfs.hr_hundredths, "Chinese HR display");
  assert(same(m.pfs.ci95_thousandths.map(toHundredths), f.pfs.ci95_hundredths), "Chinese CI display");
  assert(!same(d.pfs.medians_tenths, p.pfs.medians_tenths), "distinct global PFS medians");
  assert(same(d.os, o.os), "same-row global OS fields");
  return "Table row N=672 belongs to global MONALEESA-7; PFS 27.6/14.7 and .672 [.448, 1.009] belongs to the Chinese phase II subgroup N=156.";
}

if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  const evidence = JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"));
  console.log(verifyMonaleesa7(evidence));
}
