"use strict";
// Run offline with: node verify.js | diff - results.json
// Only aggregate fields printed in the article are used.
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const r = n => Number(n.toFixed(9));
function simpson(f, a, b) {
  const n = 20000;
  const h = (b - a) / n;
  let s = f(a) + f(b);
  for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(a + i * h);
  return h * s / 3;
}
function tTwoSided(t, df) {
  const f = a => Math.max(0, Math.cos(a)) ** (df - 1);
  return simpson(f, Math.atan(Math.abs(t) / Math.sqrt(df)), Math.PI / 2) / simpson(f, 0, Math.PI / 2);
}
const a = x.age.normalCognition;
const b = x.age.mildCognitiveImpairment;
const va = Number(a.sd) ** 2;
const vb = Number(b.sd) ** 2;
const ma = va / a.n;
const mb = vb / b.n;
const diff = Number(a.mean) - Number(b.mean);
const pooledDf = a.n + b.n - 2;
const pooledVar = ((a.n - 1) * va + (b.n - 1) * vb) / pooledDf;
const tp = diff / Math.sqrt(pooledVar * (1 / a.n + 1 / b.n));
const dw = (ma + mb) ** 2 / (ma ** 2 / (a.n - 1) + mb ** 2 / (b.n - 1));
const tw = diff / Math.sqrt(ma + mb);
const sl = x.table4.cohortSlices;
const total4 = sl.reduce((v, a) => v + a.n, 0);
const ageWeightedMean = (a.n * Number(a.mean) + b.n * Number(b.mean)) / (a.n + b.n);
const mp = /^[-]?\d*\.?\d+$/.test(x.age.table1P) ? Number(x.age.table1P) : NaN;
console.log(JSON.stringify({
  table4Coefficient: {printed: sl[1].r, allowableRangeForPearsonOrSpearman: [-1,1], excessBeyondRange: r(Math.abs(Number(sl[1].r)) - 1), sameTableFirstBandWithinRange: Math.abs(Number(sl[0].r)) <= 1, matchingTable3WithinRange: Math.abs(Number(x.table4.matchingTable3.r)) <= 1},
  educationStrata: {sumAcrossNonoverlappingEducationBands: total4, statedNC: x.cohort.normalCognition, excessOverStatedNC: total4 - x.cohort.normalCognition, sameVariablePairTable3N: x.table4.matchingTable3.n, NCPlusMCI: x.cohort.normalCognition + x.cohort.mildCognitiveImpairment, statedTotal: x.cohort.total},
  table1Age: {printedP: mp, methodsAlpha: Number(x.analysisRule.nominalAlpha), printedBelowAlpha: mp < Number(x.analysisRule.nominalAlpha), printedNCMinusMCIMeanYears: r(diff), assumedUnadjustedPooledVarianceT: {df: pooledDf, t: r(tp), twoSidedP: r(tTwoSided(tp, pooledDf))}, assumedUnadjustedWelchT: {df: r(dw), t: r(tw), twoSidedP: r(tTwoSided(tw, dw))}, groupWeightedMeanYears: r(ageWeightedMean), printedTotalMeanYears: Number(x.age.totalMean)}
}, null, 2));
