"use strict";

const N = 2561;
const ageTable = [
  {printed: "<55", count: 272, printedPercent: "10.6"},
  {printed: "55-60", count: 1352, printedPercent: "52.8"},
  {printed: ">=70", count: 937, printedPercent: "36.6"}
];
const tenYear = [
  {period: "2001-2010", n: 734, younger: 90, older: 324, printedOlderPercent: "44.1"},
  {period: "2011-2020", n: 1827, younger: 182, older: 815, printedOlderPercent: "44.6"}
];
const fiveYear = [
  {period: "2001-2005", n: 284, younger: 37, older: 118, printedOlderPercent: "41.5"},
  {period: "2006-2010", n: 450, younger: 53, older: 206, printedOlderPercent: "45.8"},
  {period: "2011-2015", n: 869, younger: 93, older: 426, printedOlderPercent: "49.0"},
  {period: "2016-2020", n: 958, younger: 89, older: 389, printedOlderPercent: "40.6"}
];
const sum = (rows,key) => rows.reduce((acc,r) => acc+r[key],0);
const pct = (k,n) => 100*k/n;
const withPercent = rows => rows.map(r => ({...r,replayOlderPercent: pct(r.older,r.n).toFixed(1)}));

const medianPosition = (N+1)/2;
const ageAtMost60 = ageTable[0].count+ageTable[1].count;
const tenOlder = sum(tenYear,"older"), fiveOlder = sum(fiveYear,"older");
const controls = {
  groupSizesAllMatch: sum(tenYear,"n")===N&&sum(fiveYear,"n")===N&&sum(ageTable,"count")===N,
  countUnder55Matches: ageTable[0].count===sum(tenYear,"younger")&&ageTable[0].count===sum(fiveYear,"younger"),
  twoTenYearOlderCountsRecoverFromFiveYear: fiveYear[0].older+fiveYear[1].older===tenYear[0].older
    &&fiveYear[2].older+fiveYear[3].older===tenYear[1].older,
  allPeriodPrintedOlderPercentsRound: [...withPercent(tenYear),...withPercent(fiveYear)].every(x=>x.printedOlderPercent===x.replayOlderPercent)
};
if (!Object.values(controls).every(Boolean)) throw Error("period controls did not close");
if (!(medianPosition===1281&&ageAtMost60===1624&&ageAtMost60>=medianPosition)) throw Error("rank check");
if (!(tenOlder===1139&&fiveOlder===1139&&tenOlder-ageTable[2].count===202)) throw Error("count check");

console.log(JSON.stringify({
  table1:{n:N,agePrint:"68 (20-93)",printedAgeBins:ageTable},
  medianBoundIfSameExhaustiveAgeBins:{ordinaryMedianRank:medianPosition,printedCountAtMost60:ageAtMost60,
    medianUpperYears:60,deltaYearsToPrintedMedian:68-60},
  olderCounts:{table1:ageTable[2].count,decades:tenOlder,fiveYearPeriods:fiveOlder,countDifference:tenOlder-ageTable[2].count,
    table1PctSameTotal:pct(ageTable[2].count,N).toFixed(6),periodPctSameTotal:pct(tenOlder,N).toFixed(6),
    differenceInPctPointsSameTotal:pct(tenOlder-ageTable[2].count,N).toFixed(6)},
  controls,
  table2A:withPercent(tenYear),
  table2B:withPercent(fiveYear)
},null,2));
