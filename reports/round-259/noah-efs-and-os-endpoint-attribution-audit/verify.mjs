import assert from 'node:assert/strict';
import fs from 'node:fs';
const read=n=>JSON.parse(fs.readFileSync(new URL(n,import.meta.url),'utf8'));
function audit(s){
 const j=s.jilin2016,c=s.review2021,t=s.trial,p=s.primary2010,a=s.author2013,u=s.update2014;
 const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
 const first=[...p.rates,...p.estimatesAndProbability];
 const jFirst=[...j.rates,...j.estimatesAndProbability];
 const checks={
  randomizedPositiveSum:t.randomizedPositive.reduce((x,y)=>x+y,0),
  parallelNegativeNotInRandomizedPositive:t.parallelNegative,
  domesticNumericalPrimaryFingerprintMatches:same(first,jFirst),
  olderPrimaryYearMatches:j.statedYears===p.horizonYears,
  earlyCitationMatchesFirstAuthorReport:j.reference10===p.doi&&c.reference14===p.doi,
  domesticLabelAndAuthorLabel:[j.statedLabel,p.label],
  laterCitationMatchesAuthorConference:j.reference11===a.doi,
  laterNumericalOsFingerprintMatches:same([...j.laterOS.rates,j.laterOS.hr,j.laterOS.p],[...a.OS.rates,a.OS.hr,a.OS.p]),
  distinctFiveYearOutcomesUnderPoint05:{os:a.OS.p<.05,breastCancerSpecific:a.BCSS.p<.05,eventFree:u.efsP<.05},
  printedFollowupValues:[j.followupYears,u.medianFollowupYears],
 };
 assert.equal(checks.randomizedPositiveSum,c.positiveCohort);
 assert.ok(checks.domesticNumericalPrimaryFingerprintMatches&&checks.earlyCitationMatchesFirstAuthorReport&&checks.olderPrimaryYearMatches);
 assert.deepEqual(checks.domesticLabelAndAuthorLabel,["DFS","EFS"]);
 assert.ok(checks.laterCitationMatchesAuthorConference&&checks.laterNumericalOsFingerprintMatches);
 assert.deepEqual(checks.distinctFiveYearOutcomesUnderPoint05,{os:false,breastCancerSpecific:true,eventFree:true});
 assert.deepEqual(checks.printedFollowupValues,[5.4,5.4]);
 return checks;
}
const r=audit(read('./source-values.json'));
assert.deepEqual(r,read('./results.json'));
console.log(JSON.stringify(r,null,2));
