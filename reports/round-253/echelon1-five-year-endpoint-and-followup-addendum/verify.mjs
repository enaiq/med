import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

export function verify(d) {
  const rnd=(x,k=6)=>Number(x.toFixed(k));
  const half=0.5/10**d.timePrecisionInMonths;
  const summary=Object.fromEntries(Object.entries(d.data).map(([key,entry])=>{
    const [a,b]=entry.range;
    const gap=rnd(Math.max(entry.median-b,a-entry.median,0));
    const gapAfterRounding=rnd(Math.max(gap-2*half,0));
    return [key,{rangeType:entry.rangeType,medianInPrintedReportedRange:gap===0,gapInMonths:gap,minimumGapAllowingRoundedNumbers:gapAfterRounding}];
  }));
  assert.equal(d.chinaGuideline.referenceDOI,d.trial.fiveYearDoi);
  assert.deepEqual(d.chinaGuideline.rates,d.data.lancet2021.pfs5);
  assert.equal(d.chinaGuideline.p,d.data.lancet2021.p);
  assert(d.chinaGuideline.endpoint!==d.data.lancet2021.endpoint);
  assert.deepEqual(d.data.eha2021,d.data.ioncol2021);
  assert.deepEqual(d.data.ash2020.range,d.data.eha2021.range);
  assert.equal(d.data.ash2020.rangeType,d.data.eha2021.rangeType);
  assert(summary.ash2020.medianInPrintedReportedRange);
  assert(summary.lancet2021.medianInPrintedReportedRange);
  assert.equal(summary.eha2021.minimumGapAllowingRoundedNumbers,4.1);
  assert.equal(summary.ioncol2021.minimumGapAllowingRoundedNumbers,4.1);
  return {endpointAlignment:{trialRandomized:d.trial.randomized.reduce((a,b)=>a+b,0),correctDirectReference:d.chinaGuideline.referenceDOI,identicalFiveYearRatesAndP:true,endpointLabels:[d.chinaGuideline.endpoint,d.data.lancet2021.endpoint]},comparisonBySource:summary,ehaAndDomesticReportPrintedValuesEqual:true,earlyAndLaterConferenceIntervalEndpointsEqual:true};
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href) {
  const read=n=>JSON.parse(readFileSync(new URL(n,import.meta.url),'utf8'));
  const out=verify(read('source-values.json'));
  assert.deepEqual(out,verify(read('source-values.json')));
  assert.deepEqual(out,read('results.json'));
  console.log(JSON.stringify(out,null,2));
}
