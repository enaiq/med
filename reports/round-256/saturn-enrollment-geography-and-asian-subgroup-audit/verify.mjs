import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

export function verify(d) {
  const {saturn:s,cn15:a,cn12:b,asian:c}=d;
  const sum=x=>x.reduce((z,i)=>z+i,0);
  const randomized=sum(s.randomized), pfs=sum(s.pfsAnalysis), asian=sum(c.randomizedByCountry.map(x=>x[1]));
  assert.equal(a.doiCited,s.doi);
  assert.equal(b.doiCited,c.doi);
  assert.deepEqual(a.pfsAllWeeks,s.pfsAll.weeks);
  assert.equal(a.pfsAllHR,s.pfsAll.hr);
  assert.equal(asian,c.randomized);
  assert.equal(Math.round(100*asian/randomized),c.authorsReportedAsiaFractionWholePercent);
  assert.equal(b.p,c.pForOS);
  assert.equal(b.endpoint,"OS");
  assert(b.subgroup!==c.osSubgroup);
  assert(randomized>a.entered && pfs>a.entered);
  return {population:{randomized,pfsAnalysis:pfs,runIn:s.runIn,randomizedMinusPrintedEntered:randomized-a.entered,pfsAnalysisMinusPrintedEntered:pfs-a.entered,asianCentresCount:asian,asianFractionOfRandomizedPrintedPrecision:Math.round(100*asian/randomized),separateExclusionInAsianAnalysis:c.excludedFromPrintedAsiaAnalysis},directCitationAlignment:{firstArticlePFSWeeksAndHRMatch:true,secondArticlePAndEndpointMatch:true,samePAttachedToLabels:[b.subgroup,c.osSubgroup]}};
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href) {
  const read=n=>JSON.parse(readFileSync(new URL(n,import.meta.url),'utf8'));
  const z=verify(read('source-values.json'));
  assert.deepEqual(z,verify(read('source-values.json')));
  assert.deepEqual(z,read('results.json'));
  console.log(JSON.stringify(z,null,2));
}
