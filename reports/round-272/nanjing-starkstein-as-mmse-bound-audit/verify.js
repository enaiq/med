"use strict";
const fs = require("node:fs");
const path = require("node:path");
const input = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf-8"));
const sum = xs => xs.reduce((a, b) => a + b, 0);
const n = input.table_group_n, N = sum(n), m = input.table_1_mmse.mean, s = input.table_1_mmse.sd;
const unit = 10 ** input.report_decimals, half = 0.5 / unit;
function possibleTotal(groupN, printed, bounds) {
  const scaled = Math.round(printed * unit);
  const list = [];
  for (let k = groupN * bounds[0]; k <= groupN * bounds[1]; k++) {
    if (2 * Math.abs(unit * k - groupN * scaled) <= groupN) list.push(k);
  }
  return list;
}
const actual = n.map((ni, i) => possibleTotal(ni, input.as_means_printed[i], input.as_raw_total_allowed_aggregate_range));
const alternative = input.recruited_or_enrolled.map((ni, i) => possibleTotal(ni, input.as_means_printed[i], input.as_raw_total_allowed_aggregate_range));
const recovered = input.recruited_or_enrolled.map((x, i) => x - input.reported_exclusions_after_enrollment[i]);
const upper = input.standard_mmse_upper_score, mmseSourceN = n[1], mu = m[1];
const muLo = mu - half, muHi = mu + half, sdLo = s[1] - half;
function sdBound(lower) {
  const at = Math.max(muLo, Math.min(muHi, (lower + upper) / 2));
  return Math.sqrt(mmseSourceN / (mmseSourceN - 1) * (at - lower) * (upper - at));
}
const lowerClosed = input.mmse_methods_upper_endpoint_of_excluded_value;
const upperContinuous = sdBound(lowerClosed), upperInteger = sdBound(lowerClosed + 1);
const grandMean = sum(n.map((ni, i) => ni * m[i])) / N;
const ssBetween = sum(n.map((ni, i) => ni * (m[i] - grandMean) ** 2));
const ssWithin = sum(n.map((ni, i) => (ni - 1) * s[i] ** 2));
const d1 = n.length - 1, d2 = N - n.length;
if (d1 !== 2) throw new Error("F tail here is specialized to numerator df 2");
const f = (ssBetween / d1) / (ssWithin / d2);
const p = (1 + 2 * f / d2) ** (-d2 / 2);
const counts = input.table_sex_mf;
const marginals = [sum(counts.map(r => r[0])), sum(counts.map(r => r[1]))];
const x2 = sum(counts.map((row, i) => sum(row.map((obs, j) => {
  const ex = n[i] * marginals[j] / N;
  return (obs - ex) ** 2 / ex;
}))));
const checks = {cohortRolesClose: recovered.every((ni, i) => ni === n[i]),
  sexCountsClose: counts.every((row, i) => sum(row) === n[i]),
  asTotalsUniqueAtTableN: actual.every(c => c.length === 1),
  twoAsCountsExcludedAtEarlierN: alternative.filter(c => !c.length).length === 2,
  printedSdLowerAboveConservativeBound: sdLo > upperContinuous,
  anovaPRoundsToPrint: Math.round(p * unit) / unit === input.table_1_mmse.printed_anova_p,
  sexPearsonPRoundsToPrint: Math.round(Math.exp(-x2 / 2) * unit) / unit === input.table_pearson_sex_p};
if (!Object.values(checks).every(Boolean)) throw new Error(JSON.stringify(checks));
console.log(JSON.stringify({groupOrder: input.group_order, cohortClosure: {enrolledTotal: sum(input.recruited_or_enrolled),
  documentedExclusions: sum(input.reported_exclusions_after_enrollment), tableN: recovered, tableTotal: N},
  unitWeightedAsTotals: {table: actual, earlier: alternative},
  mmseForPdnpa: {n: mmseSourceN, meanPrint: mu, sdPrint: s[1],
  meanPermittedRangeClosed: [muLo, muHi], sdLowerPrint: sdLo,
  sdUpperIfEligibleAndContinuousConservative: upperContinuous, sdUpperIfEligibleAndInteger: upperInteger,
  minimumGapConservative: sdLo - upperContinuous},
  positiveControls: {tableMmseAnova: {F: f, df: [d1, d2], p}, tableSexPearson: {chi2: x2, df: 2, p: Math.exp(-x2 / 2)}}, checks}, null, 2));
