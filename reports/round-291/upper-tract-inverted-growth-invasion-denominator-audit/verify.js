"use strict";

const pct = (count, denominator) => 100 * count / denominator;
const roundedPct = (count, denominator) => Math.round(pct(count, denominator));

const whole = 97;
const invasive = 39;
const rows = [
  {field: "lamina propria", count: 15, printedDenominator: 97, printedIntegerPercent: 15},
  {field: "periureteral soft tissue/adipose", count: 14, printedDenominator: 97, printedIntegerPercent: 14},
  {field: "muscularis propria", count: 9, printedDenominator: 39, printedIntegerPercent: 9},
  {field: "seminal vesicle", count: 1, printedDenominator: 97, printedIntegerPercent: 1}
].map(x => ({
  ...x,
  percentUsingPrintedDenominator: pct(x.count, x.printedDenominator).toFixed(6),
  roundedUsingPrintedDenominator: roundedPct(x.count, x.printedDenominator),
  percentIfUsingWholeCohort: pct(x.count, whole).toFixed(6),
  roundedIfUsingWholeCohort: roundedPct(x.count, whole)
}));
const consistent = rows.map(x => x.roundedUsingPrintedDenominator === x.printedIntegerPercent);
if (JSON.stringify(consistent) !== "[true,true,false,true]") throw Error("unexpected consistency vector");
if (rows[2].roundedIfUsingWholeCohort !== 9 || rows[2].roundedUsingPrintedDenominator !== 23) {
  throw Error("unexpected denominator check");
}
if (rows.reduce((a,b) => a + b.count, 0) !== invasive) throw Error("unexpected printed count sum");

const out = {
  emoryAbstract: {
    upperTractSite: "primary ureter",
    wholeCohort: whole,
    invasiveInOverallCohort: invasive,
    invasionPercentUsingWholeCohort: pct(invasive, whole).toFixed(6),
    printedDenominatorConsistencyForRows: consistent,
    depthRows: rows
  },
  separateIndianaAuthorAbstract: {
    inHousePatients: 352,
    inHouseMaterials: 383,
    separatelyReportedInvertedGrowthCount: 8,
    consultationPatients: 168,
    consultationMaterials: 181
  }
};
console.log(JSON.stringify(out, null, 2));
