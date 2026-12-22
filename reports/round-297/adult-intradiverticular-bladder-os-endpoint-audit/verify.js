"use strict";

const n = 22;
const histology = { nonInvasiveUrothelial: 9, invasiveUrothelial: 10, smallCell: 3 };
const synchronousBladderOutsideDiverticulum = { nonInvasiveUrothelial: 6, invasiveUrothelial: 2 };
const otherCauseDeathsReportedInNonInvasiveGroup = 2;
const followUpT1 = { T1InsideDiverticulum: 8, TaInsideT1Outside: 2, reportedTotal: 10 };
const sum = values => values.reduce((total, value) => total + value, 0);
const total = sum(Object.values(histology));
const stagedT1 = followUpT1.T1InsideDiverticulum + followUpT1.TaInsideT1Outside;
if (total !== n || stagedT1 !== followUpT1.reportedTotal ||
    otherCauseDeathsReportedInNonInvasiveGroup > histology.nonInvasiveUrothelial)
  throw Error("check aggregate transcription");
console.log(JSON.stringify({
  doi: "10.1186/s13000-014-0222-8",
  aggregateParent: { count: n, printedAgeYears: { minimum: 39, maximum: 85 }, histology, histologyCountSum: total },
  endpointWords: {
    reportedAnalysisLabel: "overall survival",
    reportedEventDefinition: "death due to bladder cancer",
    referencedObservedAllCauseDefinition: "death from any cause",
    nonInvasiveUrothelialGroupCount: histology.nonInvasiveUrothelial,
    otherCauseDeathsReportedInNonInvasiveGroup,
    samePopulationAndWindowConditionalEvents: {
      countEligibleUnderAllCauseEvent: otherCauseDeathsReportedInNonInvasiveGroup,
      countEligibleUnderBladderCancerDeathEvent: 0
    }
  },
  synchronousOutsideDiverticulum: Object.fromEntries(Object.entries(synchronousBladderOutsideDiverticulum)
    .map(([k, v]) => [k, { count: v, group: histology[k], crudePercent: 100 * v / histology[k] }])),
  t1DefinitionControl: { ...followUpT1, totalByPrintedComposition: stagedT1 }
}, null, 2));
