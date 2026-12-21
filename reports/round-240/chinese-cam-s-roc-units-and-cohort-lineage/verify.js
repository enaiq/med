'use strict';
const fs=require('node:fs'),path=require('node:path');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const a=d.validation,b=d.citedReuse;
const check=(x,msg)=>{if(!x)throw new Error(msg)};
function possibles(n,t,mode='halfUp') {
  const ks=[];
  for(let k=0;k<=n;k++){
    const z=2000*k,lo=(2*t-1)*n,hi=(2*t+1)*n;
    const included=mode==='halfEven'
      ?(z>lo&&z<hi)||((t%2===0)&&(z===lo||z===hi))
      :z>=lo&&z<hi;
    if(included)ks.push(k);
  }
  return ks;
}
function firstN(t,mode){
  for(let n=1;n<=a.assessmentTotals.overall;n++)if(possibles(n,t,mode).length)return n;
  return null;
}
function commonN(N,mode){
  const possiblePositiveDenominators=[];
  for(let p=1;p<N;p++){
    if(a.versions.every(v=>possibles(p,v.sensitivityThousandths,mode).length&&possibles(N-p,v.specificityThousandths,mode).length))possiblePositiveDenominators.push(p);
  }
  return {total:N,mode,possibleCount:possiblePositiveDenominators.length,minPositiveDenominator:possiblePositiveDenominators[0]??null};
}
const participantNegative=a.participants-a.podParticipants;
const versions=a.versions.map(v=>{
  const ranks=Array.from({length:v.scoreRange[1]-v.scoreRange[0]+1},(_,k)=>k+v.scoreRange[0]);
  const thresholdBoundaryDifference=ranks.filter(q=>(q>v.resultsStrictOver)!==(q>=v.discussionAtLeast));
  const halfpointAndInclusiveIdentical=ranks.every(q=>(q>=v.rocThreshold)===(q>=v.discussionAtLeast));
  return {name:v.name,printedSensitivity:v.sensitivityThousandths/1000,printedSpecificity:v.specificityThousandths/1000,
    fromPrintedPersonHits:v.bodyPersonHits[0]/v.bodyPersonHits[1],printedPersonDenominator:v.bodyPersonHits[1],
    patientLevelNumeratorGridSizes:[possibles(a.podParticipants,v.sensitivityThousandths).length,possibles(participantNegative,v.specificityThousandths).length],
    minimumReferenceDenominators:[firstN(v.sensitivityThousandths,'halfUp'),firstN(v.specificityThousandths,'halfUp')],
    halfpointAndInclusiveIdentical,thresholdBoundaryDifference};
});
const totals=[a.participants,a.assessmentTotals.postoperative,a.assessmentTotals.overall];
const repeatedAndPatient=totals.flatMap(N=>['halfUp','halfEven'].map(m=>commonN(N,m)));
const days=(A,B)=>(Date.parse(B)-Date.parse(A))/86400000;
const progression=z=>[z.screened-z.screeningExclusions===z.enrolled,z.enrolled-z.postEnrollmentExclusions===z.participants];
const podPct=z=>100*z.podParticipants/z.participants;
const sumBy=(x,f)=>x.reduce((y,w)=>y+f(w),0);
const props={
 sharedEthics:a.ethics===b.ethics,sharedStart:a.studyWindowPublishedDate[0]===b.studyWindowPublishedDate[0],
 latterEndAfterFormerDays:days(a.studyWindowPublishedDate[1],b.studyWindowPublishedDate[1]),
 validationFlowChecks:progression(a),postoperativePlusPreoperativeMatches:a.assessmentTotals.preoperative+a.assessmentTotals.postoperative===a.assessmentTotals.overall,
 citedFlowChecks:progression(b),validationPodPct:podPct(a),citedPodPct:podPct(b),
 citedPostoperativeParticipants:sumBy(b.assessmentCompletionsAcrossPeople,x=>x.people),
 citedPostoperativeAssessmentTotal:sumBy(b.assessmentCompletionsAcrossPeople,x=>x.assessments*x.people)
};
check(versions[0].minimumReferenceDenominators[1]===154&&versions.every(v=>v.patientLevelNumeratorGridSizes.every(n=>n===0)),'patient bounds');
check(repeatedAndPatient.filter(x=>x.mode==='halfUp').map(x=>x.possibleCount).join(',')==='0,8,23','integer grid');
check(props.sharedEthics&&props.sharedStart&&props.latterEndAfterFormerDays===24&&props.validationFlowChecks.every(Boolean)&&props.citedFlowChecks.every(Boolean),'cohort properties');
check(props.postoperativePlusPreoperativeMatches&&props.citedPostoperativeParticipants===b.participants,'assessment units');
console.log(JSON.stringify({patientRefMarginal:[a.podParticipants,participantNegative],versions,repeatedAndPatient,cohortLineageAndControls:props},null,2));
