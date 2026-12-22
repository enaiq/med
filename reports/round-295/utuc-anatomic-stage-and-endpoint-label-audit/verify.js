"use strict";

const cohort = { all: 1436, renalPelvis: 842, ureter: 594 };
const stage = [
  { label: "pT0/Tis/pTa", all: 303, renalPelvis: 179, ureter: 303, displayed: [211, 213, 209] },
  { label: "pT1",         all: 334, renalPelvis: 206, ureter: 128, displayed: [233, 245, 215] },
  { label: "pT2",         all: 299, renalPelvis: 127, ureter: 172, displayed: [208, 151, 290] },
  { label: "pT3",         all: 430, renalPelvis: 268, ureter: 162, displayed: [299, 318, 273] },
  { label: "pT4",         all: 70,  renalPelvis: 62,  ureter: 8,   displayed: [49, 74, 13] }
];
const columns = ["all", "renalPelvis", "ureter"];
const sum = a => a.reduce((s, x) => s + x, 0);
const sameTenthPercent = (k, n, t) => (2*t-1)*n <= 2000*k && 2000*k < (2*t+1)*n;
const p1 = (k, n) => Math.floor((2000*k+n)/(2*n))/10;

const sums = Object.fromEntries(columns.map(c => [c, sum(stage.map(r => r[c]))]));
const first = stage[0];
const matchingPrintedUreterRate = [];
for (let k = 0; k <= cohort.ureter; k++)
  if (sameTenthPercent(k, cohort.ureter, first.displayed[2])) matchingPrintedUreterRate.push(k);
const ureterFromRow = first.all-first.renalPelvis;
const ureterFromColumn = cohort.ureter-sum(stage.slice(1).map(r => r.ureter));
const controls = stage.slice(1).map(r => ({
  label:r.label,
  rowCloses:r.all===r.renalPelvis+r.ureter,
  percentCloses: columns.map((c,j)=>sameTenthPercent(r[c],cohort[c],r.displayed[j]))
}));
const p = { cssResultsSection: 0.016, dfsResultsSectionCssSentence: 0.007,
            table2CSS: 0.016, table2DFS: 0.007 };
if (cohort.renalPelvis+cohort.ureter!==cohort.all || sums.all!==cohort.all ||
    sums.renalPelvis!==cohort.renalPelvis || sums.ureter!==773 ||
    ureterFromRow!==124 || ureterFromColumn!==124 ||
    matchingPrintedUreterRate.length!==1 || matchingPrintedUreterRate[0]!==124 ||
    controls.some(x=>!x.rowCloses||x.percentCloses.some(v=>!v)) ||
    p.dfsResultsSectionCssSentence!==p.table2DFS || p.dfsResultsSectionCssSentence===p.table2CSS)
  throw Error("transcription or replay invariant failed");

console.log(JSON.stringify({
  units: { percent: "percent", displayed: "tenths of one percent" },
  doi: "10.3390/jcm9123866",
  cohort,
  table1: {
    stagePrinted: stage, printedColumnSums: sums, printedUreterColumnExcess:sums.ureter-cohort.ureter,
    firstRowPrintedGroupsSum:first.renalPelvis+first.ureter,
    firstRowPrintedUreterRateUnderColumnDenominator:100*first.ureter/cohort.ureter,
    firstRowPrintedUreterRateRoundedToOneDecimal:p1(first.ureter,cohort.ureter),
    firstRowUreterIfPrintedTotalAndOtherGroupRetained:ureterFromRow,
    firstRowUreterIfOtherStagesAndColumnTotalRetained:ureterFromColumn,
    firstRowUreterIntegerNumeratorsForPrinted20Point9Percent:matchingPrintedUreterRate,
    conditional124Over594Percent:100*ureterFromRow/cohort.ureter,
    otherStageRowsControls:controls
  },
  table2: { ageComparison: "≥70 vs <70", printedAndSectionP:p, printedTableHR:{CSS:1.401,DFS:1.325},
    cssTextInDFSMatchesTableDFS:p.dfsResultsSectionCssSentence===p.table2DFS,
    cssResultsMatchesTableCSS:p.cssResultsSection===p.table2CSS }
}, null, 2));
