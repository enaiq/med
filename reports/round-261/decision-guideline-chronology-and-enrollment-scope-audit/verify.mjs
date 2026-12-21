import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
function derive(s){
  const r=x=>Math.round(x*1000000)/1000000;
  const date=x=>Date.parse(x+"T00:00:00Z");
  const sum=x=>x.reduce((a,b)=>a+b,0);
  const t=s.trial, c=s.chronology, q=s.scope;
  const printedScope=x=>r(100*x.nAsMetastatic/t.randomized);
  const equalPfs=x=>x.medianPfs.every((v,i)=>v===t.centralMedianPfsMonths[i]);
  return{
    timeline:{recruitmentStart:t.registrationRecruitmentStart,firstFormalIssue:t.firstFormalIssueDate,daysRecruitmentStartToIssue:(date(t.firstFormalIssueDate)-date(t.registrationRecruitmentStart))/86400000,firstIssueYearPrecedesNamedEdition:Number(t.firstFormalIssueDate.slice(0,4))<c.ataNamedEdition,bothPhaseIIIAlreadyPublishedAtGuidelineWriting:c.ataSaysBothPublishedAtWriting},
    enrolled:{randomized:t.randomized,randomizedArmSum:sum(t.groups),safetyArmSum:sum(t.safetyGroups),meetingImpliedMetastaticPercent:printedScope(q.cscoMeeting),authorizedExcerptImpliedMetastaticPercent:printedScope(q.cscoAuthorizedExcerpt),independentRegulatoryMetastaticPercent:q.independentUsLabel.printedMetastaticPercent,percentagePointGapFromAll:r(printedScope(q.cscoMeeting)-q.independentUsLabel.printedMetastaticPercent)},
    pfsPositiveControl:{meetingPfsMatches:equalPfs(q.cscoMeeting),authorizedExcerptPfsMatches:equalPfs(q.cscoAuthorizedExcerpt),medianDifferenceMonths:r(t.centralMedianPfsMonths[0]-t.centralMedianPfsMonths[1]),relativeHazardReductionPercent:r(100*(1-t.centralPfsHr)),agreesWithAuthorizedExcerpt:r(100*(1-t.centralPfsHr))===q.cscoAuthorizedExcerpt.reductionPct}
  };
}
const source=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
const got=derive(source);
assert.deepEqual(got,expected);
assert.equal(got.enrolled.randomizedArmSum,417);
assert.equal(got.enrolled.safetyArmSum,416);
assert.equal(got.enrolled.percentagePointGapFromAll,4);
assert.equal(got.timeline.firstIssueYearPrecedesNamedEdition,true);
assert.equal(got.pfsPositiveControl.meetingPfsMatches,true);
assert.equal(got.pfsPositiveControl.authorizedExcerptPfsMatches,true);
assert.equal(got.pfsPositiveControl.agreesWithAuthorizedExcerpt,true);
console.log(JSON.stringify(got,null,2));
