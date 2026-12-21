// Integer counts are published at group level. No patient rows or images.
const n=14, spinalBodyN=13, spinalBodyPositive=12, spinalAbstractPositive=13;
const hearingAssessN=8, hearingPositive=7, hearingNormal=1;
const pct=(x,k)=>Number((100*x/k).toFixed(8));
const binRange=(p,k,n)=>[p,p+n-k];
const spinalRange=binRange(spinalBodyPositive,spinalBodyN,n);
const hearingRange=binRange(hearingPositive,hearingAssessN,n);
const result={
 cohortN:n,
 spinal:{
  abstract:[spinalAbstractPositive,n,pct(spinalAbstractPositive,n)],
  assessed:[spinalBodyPositive,spinalBodyN,pct(spinalBodyPositive,spinalBodyN)],
  alreadyObservedAsFractionOfCohort:pct(spinalBodyPositive,n),
  unassessed:n-spinalBodyN,
  sameDefinitionCountBounds:spinalRange
 },
 hearing:{
  symptoms:[n,n,100],
  assessedPositive:[hearingPositive,hearingAssessN,pct(hearingPositive,hearingAssessN)],
  assessedNormal:hearingNormal, notInAssessment:n-hearingAssessN,
  sameDefinitionCountBounds:hearingRange,
  sameDefinitionPercentBounds:hearingRange.map(x=>pct(x,n)),
  discussionPercentage:100
 },
 positiveControls:{
  ataxiaPercentage:pct(12,n), pyramidalPercentage:pct(12,n), triadPercentage:pct(10,n)
 }
};
if(spinalRange[1]!==spinalAbstractPositive||hearingNormal+hearingPositive!==hearingAssessN||hearingRange[1]!==n-1)throw Error("group arithmetic");
console.log(JSON.stringify(result,null,2));
