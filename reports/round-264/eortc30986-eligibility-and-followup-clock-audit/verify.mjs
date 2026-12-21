import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
function derive(s){
 const a=s.trial,b=s.cn;
 const sum=x=>x.reduce((u,v)=>u+v,0);
 const candidates=(print,n)=>Array.from({length:n+1},(_,i)=>i).filter(i=>100*i/n>=print-.05-1e-12&&100*i/n<print+.05-1e-12);
 return {
  publicationRoles:{finalIssueYear:a.issueYear,originalOnlineYear:a.firstOnlineYear,citedFinalIssue:b.referenceIssue,earlierEdition:s.early.quotedPublicationRole},
  enrollment:{randomized:s.trial.randomized,armSum:sum(a.armCounts),chinaTextAppliesGfrToN:b.scopeAppliesGfrToN,armCenters:a.institutions,operationalLogic:[{Gfr:true,Ps2:false},{Gfr:false,Ps2:true},{Gfr:true,Ps2:true},{Gfr:false,Ps2:false}].map(k=>({...k,eortcEligibleOnEitherCondition:k.Gfr||k.Ps2,quotedRenalOnlyConstraint:k.Gfr}))},
  clock:{enrollmentYearsOriginal:a.afterYearsRandomization,yearsAttachedToObservationInChina:b.observationYearsText,followupYearsOriginal:a.medianFollowupYears,followupYearsChina:b.followupYearsWithMeanLabel,originalFollowupStatistic:"median",chinaFollowupStatistic:"mean"},
  positiveControls:{bestRatesCopied:b.responsePct.every((x,i)=>x===a.response.bestPct[i]),bestCountsAtPrintedPrecision:a.response.bestPct.map((x,i)=>candidates(x,a.armCounts[i])),confirmedCountsAtPrintedPrecision:a.response.confirmedPct.map((x,i)=>candidates(x,a.armCounts[i]))}
 };
}
const source=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
const result=derive(source);
assert.deepEqual(result,expected);
assert.equal(result.enrollment.armSum,238);
assert.equal(result.enrollment.operationalLogic[1].eortcEligibleOnEitherCondition,true);
assert.equal(result.enrollment.operationalLogic[1].quotedRenalOnlyConstraint,false);
assert.deepEqual(result.positiveControls.bestCountsAtPrintedPrecision,[[49],[36]]);
assert.deepEqual(result.positiveControls.confirmedCountsAtPrintedPrecision,[[43],[25]]);
console.log(JSON.stringify(result,null,2));
