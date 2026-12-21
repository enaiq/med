import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

// 数字全部来自公开组级刊载。运算检查区间、排位列约束和原试验四个比例。
export function verify(v) {
  const round = (x, precision=6) => Number(x.toFixed(precision));
  const sum = x => x.reduce((s,t)=>s+t,0);
  const bounds = (center, n, digits) => {
    const h=n*0.5/(10**digits);
    return [round(center-h),round(center+h)];
  };
  const contains = (mm,x) => mm[0]<=x && x<=mm[1];
  const [eff,lo,hi]=v.ding.recurrentVTE;
  const [safety,slo,shi]=v.ding.majorBleeding;
  const identicalEndpoints=(lo===slo && hi===shi);
  assert.equal(v.ding.trialNames.length,v.ding.trialCount);
  assert(identicalEndpoints);
  assert(contains([lo,hi],eff));
  assert(safety>shi && shi<1);
  const safetyMinGap=round(bounds(safety,1,v.ding.printedPrecision)[0]-bounds(shi,1,v.ding.printedPrecision)[1]);
  assert(safetyMinGap>0);
  const [comparison,clo,chi]=v.yan.directFourTrialMajorBleeding;
  assert.equal(comparison,safety);
  assert(contains([clo,chi],1));
  const n=v.yan.order.length;
  const fullRankSum=n*(n+1)/2, fullSUCRASum=100*n/2;
  assert.equal(n,4);
  const audit = Object.fromEntries(Object.entries(v.yan.table4).map(([name, row])=>{
    assert.equal(row.sucra.length,n);
    assert.equal(row.meanRank.length,n);
    const u=round(sum(row.sucra)), m=round(sum(row.meanRank));
    const ur=bounds(u,n,v.yan.sucraPrecision), mr=bounds(m,n,v.yan.rankPrecision);
    const ranks=row.sucra.map(x=>round(n-(n-1)*x/100));
    const impliedRankSum=round(sum(ranks));
    const rowChecks=ranks.map((x,i)=>contains(bounds(row.meanRank[i],1,v.yan.rankPrecision),x));
    assert(rowChecks.every(Boolean));
    return [name,{sucraSum:u,sucraConservativeWindow:ur,containsCompleteSUCRASum:contains(ur,fullSUCRASum),meanRankSum:m,meanRankConservativeWindow:mr,containsCompleteMeanRankSum:contains(mr,fullRankSum),rankFromDisplayedSUCRA:ranks,rankSumFromDisplayedSUCRA:impliedRankSum,correctPrintedMeanRankRoundingByRow:rowChecks}];
  }));
  assert(!audit.recurrence.containsCompleteSUCRASum && !audit.recurrence.containsCompleteMeanRankSum);
  for(const k of ['majorBleeding','clinicallyRelevantBleeding']) {
    assert(audit[k].containsCompleteSUCRASum && audit[k].containsCompleteMeanRankSum);
    assert.equal(audit[k].rankSumFromDisplayedSUCRA,fullRankSum);
  }
  const repeatedRecurrencePair=[v.yan.table4.recurrence.sucra[1],v.yan.table4.recurrence.meanRank[1]];
  assert.deepEqual(repeatedRecurrencePair,[v.yan.table4.recurrence.sucra[3],v.yan.table4.recurrence.meanRank[3]]);
  const {caravaggio:c}=v;
  const r=c.recurrences.map((x,i)=>round(100*x/c.numberAnalyzed[i],1));
  const b=c.majorBleedings.map((x,i)=>round(100*x/c.numberAnalyzed[i],1));
  assert.deepEqual(r,c.printedRecurrencePct);
  assert.deepEqual(b,c.printedMajorBleedingPct);
  assert.equal(sum(c.registryGroupStarted),c.registrationActualEnrollment);
  assert.equal(sum(c.numberAnalyzed),v.yan.caravaggioAnalysisN);
  assert.equal(sum(v.yan.trialAnalysisN),v.yan.cohortTotal);
  return {dingPrintedComparison:{identicalIntervalEndpoints:identicalEndpoints,majorBleedingPointAboveInterval:round(safety-shi),minimumGapAllowingPrintedRounding:safetyMinGap,printedMajorBleedingIntervalContainsOne:contains([slo,shi],1),yanSeparateDirectComparisonIntervalContainsOne:contains([clo,chi],1)},yanRanking:{completeMeanRankSum:fullRankSum,completeSUCRASum:fullSUCRASum,duplicateRecurrenceGroups:[v.yan.order[1],v.yan.order[3]],duplicateRecurrencePair:repeatedRecurrencePair,endpoints:audit},caravaggioControl:{enteredTrial:c.registrationActualEnrollment,efficacyAndSafetyDenominators:c.numberAnalyzed,totalAnalyzed:sum(c.numberAnalyzed),recurrencePcts:r,majorBleedingPcts:b,fourAnalyzedTrialRowsSum:sum(v.yan.trialAnalysisN)}};
}
if(process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const read=(name)=>JSON.parse(readFileSync(new URL(name,import.meta.url),'utf8'));
  const a=verify(read('source-values.json'));
  const b=verify(read('source-values.json'));
  assert.deepEqual(a,b);
  assert.deepEqual(a,read('results.json'));
  console.log(JSON.stringify(a,null,2));
}
