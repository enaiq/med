"use strict";
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const x = JSON.parse(readFileSync(join(__dirname, "inputs.json"), "utf8"));
const N = x.upperStudyTotal, m = x.measures;
function fits(num, den, p, closed) {
  if (den <= 0) return false;
  const s = 200 * num, a = (2 * p - 1) * den, b = (2 * p + 1) * den;
  return s >= a && (closed ? s <= b : s < b);
}
function run(closed) {
  let twoAtMost = 0, twoFull = 0, threeAtMost = 0, threeFull = 0;
  let minReferencePositive = Infinity, minTP = Infinity, maxFP = 0;
  let minPPV = Infinity;
  for (let pos = 1; pos < N; pos++) for (let tp = 0; tp <= pos; tp++) {
    if (!fits(tp, pos, m.sensitivityAsPercent, closed)) continue;
    minReferencePositive = Math.min(minReferencePositive, pos);
    minTP = Math.min(minTP, tp);
    for (let neg = 1; neg <= N - pos; neg++) for (let tn = 0; tn <= neg; tn++) {
      if (!fits(tn, neg, m.specificityAsPercent, closed)) continue;
      const fp = neg - tn, isFull = pos + neg === N;
      twoAtMost++; if (isFull) twoFull++;
      maxFP = Math.max(maxFP, fp); minPPV = Math.min(minPPV, tp / (tp + fp));
      if (fits(tp, tp + fp, m.positivePredictiveValueAsPercent, closed)) {
        threeAtMost++; if (isFull) threeFull++;
      }
    }
  }
  const pMax = (m.positivePredictiveValueAsPercent + 0.5) / 100;
  return {twoAtMost,twoFull,threeAtMost,threeFull,minReferencePositive,minTP,maxFP,minPPV,PPVRoundingUpper:pMax,minFPForPPVAtThatMinTP:Math.ceil(minTP / pMax - minTP)};
}
console.log(JSON.stringify({nearestHalfOpen:run(false),conservativeClosed:run(true)},null,2));
