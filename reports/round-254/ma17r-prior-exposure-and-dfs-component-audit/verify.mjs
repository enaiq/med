import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

export function verify(d) {
  const round=(x,k=6)=>Number(x.toFixed(k));
  const total=d.paper.randomized.reduce((a,b)=>a+b,0);
  assert.equal(total,d.jebm.population);
  assert.equal(d.paper.doi,d.jebm.referenceDoi);
  assert(d.jebm.priorTamoxifenAll && d.paper.priorTamoxifenNonePctPrinted>0);
  assert.deepEqual(d.jebm.ratesDFS5,d.asco.ratesDFS5);
  assert.equal(d.jebm.hrDFS,d.asco.hrDFS);
  assert.equal(d.jebm.pDFS,d.asco.pDFS);
  assert.deepEqual(d.csco.dfsEvents,d.asco.dfsEvents);
  assert.deepEqual(d.csco.printedRecurrenceCounts,d.asco.distantRecurrences);
  const mathRemainder=d.asco.dfsEvents.map((x,i)=>x-d.asco.distantRecurrences[i]);
  assert(mathRemainder.every(x=>x>0));
  const reduction=round(100*(1-d.asco.hrDFS));
  assert.equal(reduction,d.csco.printedNarrowedRiskReductionPct);
  const gap=round(100*(d.asco.distantRecurrences[1]/d.paper.randomized[1]-d.asco.distantRecurrences[0]/d.paper.randomized[0]));
  assert.equal(round(gap,1),d.csco.laterDistantRecurrenceGapPctPoints);
  return {trialRandomizedTotal:total,priorTamoxifenComparison:{reportedAllInChineseReview:d.jebm.priorTamoxifenAll,priorTamoxifenNonePercentInTrial:d.paper.priorTamoxifenNonePctPrinted,dfsRatesAndHRAndPMatchPublishedValues:true},endpointComparison:{trialPrintedDFSEvents:d.asco.dfsEvents,trialPrintedDistantRecurrences:d.asco.distantRecurrences,destinationBroaderLabelPrintsDistantRecurrenceCounts:true,arithmeticOnlyDFSEventRemainders:mathRemainder,oneMinusCompositeHRPercent:reduction,distantRecurrenceRawPercentagePointDifference:gap,rawDifferenceAtPrintedPrecision:round(gap,1)}};
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href) {
  const read=n=>JSON.parse(readFileSync(new URL(n,import.meta.url),'utf8'));
  const a=verify(read('source-values.json'));
  assert.deepEqual(a,verify(read('source-values.json')));
  assert.deepEqual(a,read('results.json'));
  console.log(JSON.stringify(a,null,2));
}
