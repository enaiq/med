// 仅使用正式出版物的组级数字。node verify.mjs > results.json
const F=x=>Number(x.toFixed(9));
const harbin={
  n:92,nAtMostThreshold:63,nAboveThreshold:29,thresholdYears:60,
  medianPrintYears:62.0,medianPrintHalfUnitYears:.05,observedAgeRange:[44,86],
  screened:609,laterality:[44,48],sex:[67,25]
};
const n=harbin.n,nBelow=harbin.nAtMostThreshold,k=n/2;
const centralOneBased=[k,k+1];
const largestNAtOrBelowIfMedianGreaterThanThreshold=k;
const upperMedian=centralOneBased.every(i=>i<=nBelow)?harbin.thresholdYears:null;
const harbinArithmetic={
  centralOneBased,
  upperMedianGivenGroupsYears:upperMedian,
  smallestRoundedMedianYears:F(harbin.medianPrintYears-harbin.medianPrintHalfUnitYears),
  minSeparationYears:F(harbin.medianPrintYears-harbin.medianPrintHalfUnitYears-upperMedian),
  maxAtMostThresholdIfMedianGreaterThanThreshold:largestNAtOrBelowIfMedianGreaterThanThreshold,
  excessAtMostThresholdCount:nBelow-largestNAtOrBelowIfMedianGreaterThanThreshold,
  screenedToAnalyzedPercent:F(100*n/harbin.screened),
  sums:[harbin.nAtMostThreshold+harbin.nAboveThreshold,harbin.laterality.reduce((s,k)=>s+k,0),harbin.sex.reduce((s,k)=>s+k,0)]
};
const reviewSource={
  reviewHornerN:502,reviewHornerMicrovascularPercent:83.5,reviewHornerTableAgeRange:[16,92],
  hornerWholeN:502,hornerIsolatedN:456,hornerMultipleN:46,
  tamhankarN:109,tamhankarOtherN:18,tamhankarIsolatedIVN:25
};
const crossCheck={
  hornerIsolationPercent:F(100*reviewSource.hornerIsolatedN/reviewSource.hornerWholeN),
  hornerMultiplePercent:F(100*reviewSource.hornerMultipleN/reviewSource.hornerWholeN),
  hornerTotal:reviewSource.hornerIsolatedN+reviewSource.hornerMultipleN,
  tamhankarPresumedMicrovascularN:reviewSource.tamhankarN-reviewSource.tamhankarOtherN,
  tamhankarPresumedMicrovascularPercent:F(100*(reviewSource.tamhankarN-reviewSource.tamhankarOtherN)/reviewSource.tamhankarN)
};
const citationRoles={
  samePrintedPercentageRange:[25,30],
  xue:{age:"over 45 years",conditioningGroup:"patients with diabetes",numeratorRole:"develop ophthalmoplegia"},
  citedJeganathan:{age:"45 years and older",conditioningGroup:"patients with acute extraocular muscle palsy",numeratorRole:"attributed to diabetes"}
};
if(harbinArithmetic.minSeparationYears!==1.95||harbinArithmetic.excessAtMostThresholdCount!==17||harbinArithmetic.sums.some(k=>k!==n)||crossCheck.hornerTotal!==502||crossCheck.tamhankarPresumedMicrovascularPercent.toFixed(1)!=="83.5") throw new Error("Published group arithmetic check failed");
console.log(JSON.stringify({citationRoles,harbin,harbinArithmetic,reviewSource,crossCheck},null,2));
