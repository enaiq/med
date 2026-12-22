"use strict";
const doi = "10.3389/fonc.2026.1784342", left = 183, right = 349;
const groups = [
 ["Concomitant CIS", 28, 66, "0.036"],
 ["Age at least 65", 68, 102, "0.079"],
 ["Male sex", 132, 229, "0.065"],
 ["BMI at least 25", 83, 159, "0.002"],
 ["Smoking history", 37, 72, "0.004"],
 ["Left-sided tumor", 88, 172, "0.012"],
 ["Hydronephrosis", 116, 192, "0.084"],
 ["Tumor size at least 2 cm", 137, 267, "0.016"],
 ["Multifocal tumor", 40, 56, "0.058"],
 ["High-grade tumor", 150, 282, "0.012"],
 ["LVI", 67, 110, "0.051"]
];
const rows = groups.map(([field,a,b,printed])=>{
 const p = a/left, q = b/right, P = (a+b)/(left+right), raw = Math.abs(p-q);
 const std = raw / Math.sqrt((p*(1-p)+q*(1-q))/2);
 const combined = raw / Math.sqrt(P*(1-P));
 return {field,a,b,printed,raw:raw.toFixed(9),avgBernoulliVariance:std.toFixed(9),
   combinedBernoulliVariance:combined.toFixed(9),rawAtPrintPrecision:raw.toFixed(3),
   avgVarianceAtPrintPrecision:std.toFixed(3),combinedVarianceAtPrintPrecision:combined.toFixed(3)};
});
const totals = {
 checked:rows.length, rawMatches:rows.filter(r=>r.printed===r.rawAtPrintPrecision).length,
 standardizedMatchesAvg:rows.filter(r=>r.printed===r.avgVarianceAtPrintPrecision).length,
 standardizedMatchesCombined:rows.filter(r=>r.printed===r.combinedVarianceAtPrintPrecision).length
};
const weightedText = { field:"Male sex", allValuesBelow:"0.010", printedTableValue:"0.014",
 difference:(0.014-0.010).toFixed(3), tableExceedsTextBound:0.014>0.010 };
const combinedCis = { numerator:28+66, denominator:left+right,
  percent:(100*(28+66)/(left+right)).toFixed(1) + "%" };
if (totals.checked!==11 || totals.rawMatches!==11 || totals.standardizedMatchesAvg!==0 ||
    totals.standardizedMatchesCombined!==0 || !weightedText.tableExceedsTextBound ||
    rows[0].avgVarianceAtPrintPrecision!=="0.096" || rows[0].combinedVarianceAtPrintPrecision!=="0.095" ||
    combinedCis.percent!=="17.7%") throw Error("published aggregate replay");
console.log(JSON.stringify({ doi, baseline:{left,right},totals,weightedText,combinedCis,rows },null,2));
