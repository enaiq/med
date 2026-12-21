import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

export function verify(d) {
  const {safety:a,chinaSecondaryReport:b,trial:t,chinaFirstReport:c}=d;
  const rnd=(x,k=6)=>Number(x.toFixed(k));
  const sum=x=>x.reduce((t,q)=>t+q,0);
  const inCI=(x,[l,h])=>l<=x&&x<=h;
  assert.equal(b.explicitArticlePMID,a.pmid);
  assert.equal(b.overallGrade3FocalOR,a.overallGrade3FocalOR);
  assert(!inCI(b.overallGrade3FocalOR,b.overallGrade3FocalCI));
  assert(inCI(a.overallGrade3FocalOR,a.overallGrade3FocalCI));
  assert.deepEqual(b.overallGrade3FocalCI,b.hematologicOtherCI);
  assert.deepEqual(b.hematologicOtherCI,a.hematologicOtherCI);
  assert.equal(b.hematologicOtherOR,a.hematologicOtherOR);
  assert.equal(b.overallGrade3OtherOR,a.overallGrade3OtherOR);
  assert.deepEqual(b.overallGrade3OtherCI,a.overallGrade3OtherCI);
  const rawArmRates=a.armEvents.map((n,i)=>rnd(100*n/a.armN[i]));
  assert.equal(sum(a.armN),a.overallPopulationN);
  assert.deepEqual(a.armN,b.publishedArmN);
  assert.deepEqual(a.armEvents,b.publishedArmEvents);
  assert.deepEqual(a.armPercentWhole,b.publishedPercentWhole);
  assert.deepEqual(rawArmRates.map(x=>rnd(x,0)),a.armPercentWhole);
  assert.deepEqual(b.rawSubgroups,a.rawSubgroups);
  assert(a.rawSubgroups.every(([e,n,pct])=>rnd(100*e/n,1)===pct));
  assert.equal(t.randomized,c.randomized);
  assert.equal(t.europeanSites,c.europeanSites);
  assert.deepEqual(t.efficacySubsetN,c.efficacySubsetN);
  assert.deepEqual(t.genotypeOtherReportedSubset,c.genotypeOtherReportedSubset);
  assert(t.siteLabel!==c.siteLabel);
  return {publishedInterval:{pointBelowPrintedLowerBy:rnd(b.overallGrade3FocalCI[0]-b.overallGrade3FocalOR),authorIntervalContainsPoint:true,sameChineseIntervalInOtherClinicalOutcomeRow:true,otherOutcomeRowMatchesOriginal:true,controlOtherOverallRowMatches:true},safetyControls:{adultAnalyzed:sum(a.armN),rawArmPct:rawArmRates,rawOtherSubgroupsPct:a.rawSubgroups.map(([e,n])=>rnd(100*e/n,1))},trialLabelControl:{siteLabels:[c.siteLabel,t.siteLabel],randomized:t.randomized,centres:t.europeanSites,comparisonGroupsSum:sum(t.efficacySubsetN),otherReportedGroupsSum:sum(t.genotypeOtherReportedSubset)}};
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href) {
  const take=name=>JSON.parse(readFileSync(new URL(name,import.meta.url),'utf8'));
  const x=verify(take('source-values.json'));
  assert.deepEqual(x,verify(take('source-values.json')));
  assert.deepEqual(x,take('results.json'));
  console.log(JSON.stringify(x,null,2));
}
