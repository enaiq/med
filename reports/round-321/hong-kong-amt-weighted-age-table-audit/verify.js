"use strict";
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const x = JSON.parse(readFileSync(join(__dirname, "inputs.json"), "utf8"));
const { invited, withCompletionDifficulty, normalCognition: n1, impairedCognition: n2, overall } = x.aggregateSizes;
const clean = n => Number(n.toFixed(10));
function span(s) {
  const last = (s.split(".")[1] || "").length;
  const d = (10 ** -last) / 2;
  return [Number(s) - d, Number(s) + d];
}
const avg = (v1,v2) => (n1 * v1 + n2 * v2) / (n1 + n2);
const rows = {};
for (const [name,[all,a,b]] of Object.entries(x.unitMeanStrings)) {
  const s = span(all);
  const t = span(a).map((v,i)=>avg(v,span(b)[i]));
  const gap = Math.max(0,s[0]-t[1],t[0]-s[1]);
  rows[name] = {printed:[all,a,b],weightedAtPrintedCenters:clean(avg(Number(a),Number(b))),weightedSpan:t.map(clean),printedOverallSpan:s.map(clean),overlap:gap===0,separation:clean(gap)};
}
console.log(JSON.stringify({flow:{invitedMinusCompletionDifficulty:invited-withCompletionDifficulty,tableGroupSum:n1+n2,tableOverall:overall},rows},null,2));
