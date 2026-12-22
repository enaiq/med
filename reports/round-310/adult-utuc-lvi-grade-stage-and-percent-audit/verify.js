"use strict";
const primarySource = "10.3389/fonc.2025.1568774";
const count = { total: 143, lviPositive: 37, lviNegative: 106 };
const stageAboveT2 = { lviPositive: 27, lviNegative: 45 };
const highGrade = { lviPositive: 22, lviNegative: 43 };
function tenths(count, total) {
  return Math.floor((2000 * count + total) / (2 * total));
}
function display(count, total) {
  return (tenths(count, total) / 10).toFixed(1) + "%";
}
const neg = count.lviNegative;
const percentCheck = [
  { field: "exfoliated cells: positive", count: 40, denominator: neg, printed: "37.3%" },
  { field: "exfoliated cells: negative", count: 66, denominator: neg, printed: "62.3%" },
  { field: "tumor side: right", count: 40, denominator: neg, printed: "37.7%" },
  { field: "tumor side: left", count: 66, denominator: neg, printed: "62.3%" }
].map(x => ({ ...x, recomputed: display(x.count, x.denominator) }));
const tableRoles = [
  { role: "LVI columns", counts: [count.lviPositive, count.lviNegative] },
  { role: "stage >T2", counts: [stageAboveT2.lviPositive, stageAboveT2.lviNegative],
    replays: [display(stageAboveT2.lviPositive, count.lviPositive), display(stageAboveT2.lviNegative, neg)] },
  { role: "high grade", counts: [highGrade.lviPositive, highGrade.lviNegative],
    replays: [display(highGrade.lviPositive, count.lviPositive), display(highGrade.lviNegative, neg)] }
];
const recordedLocations = [43, 80, 20];
const locationTotal = recordedLocations.reduce((a,b) => a+b, 0);
const lviTotal = count.lviPositive + neg;
if (count.total !== lviTotal || count.total !== locationTotal ||
    percentCheck[0].recomputed !== "37.7%" || percentCheck[1].recomputed !== percentCheck[1].printed ||
    percentCheck[0].recomputed !== percentCheck[2].printed || percentCheck[3].recomputed !== percentCheck[3].printed ||
    percentCheck[0].count + percentCheck[1].count !== neg ||
    tableRoles[1].replays.join("/") !== "73.0%/42.5%" ||
    tableRoles[2].replays.join("/") !== "59.5%/40.6%") throw new Error("aggregate check");
console.log(JSON.stringify({ primarySource, count, percentCheck, tableRoles, recordedLocations, locationTotal, lviTotal }, null, 2));
