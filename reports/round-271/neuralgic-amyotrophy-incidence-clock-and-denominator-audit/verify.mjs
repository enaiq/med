// 正式出版物组级计数；node verify.mjs > results.json
const F=x=>Number(x.toFixed(9));
const guangxi={
  abstractWindow:["2017-11","2022-11"],
  resultsCalendarYearLabels:[2017,2022],
  centerRecordedCount:47,
  centerPatientsDuringStudyLabel:100000,
  incompleteExcluded:5,
  analyzed:42,
  diagnosisDelayDays:{abstractAverage:60,discussionMedian:60}
};
const plos={
  year:2012,
  practices:2,
  practicePopulation:14118,
  screenedComplaintCases:492,
  suspected:34,
  definite:14
};
const oxford={minEligibleAge:18,included:[47,25],analyzed:[39,23],table1SexTallies:[[23,16],[13,10]]};
const derived={
  guangxiRawCountRatioPer100000:F(100000*guangxi.centerRecordedCount/guangxi.centerPatientsDuringStudyLabel),
  guangxiAfterIncomplete:guangxi.centerRecordedCount-guangxi.incompleteExcluded,
  plosPublishedCalendarYearCountPer100000:F(100000*plos.definite/plos.practicePopulation),
  plosPublishedCalendarYearCountPer1000:F(1000*plos.definite/plos.practicePopulation),
  oxfordDifferences:oxford.included.map((v,j)=>v-oxford.analyzed[j]),
  oxfordSexTableTotals:oxford.table1SexTallies.map(x=>x[0]+x[1])
};
if(derived.guangxiAfterIncomplete!==42||derived.oxfordDifferences.join()!=="8,2"||derived.oxfordSexTableTotals.join()!=="39,23"||derived.plosPublishedCalendarYearCountPer1000.toFixed(1)!=="1.0")throw new Error("Group ledger mismatch");
console.log(JSON.stringify({guangxi,plos,oxford,derived},null,2));
