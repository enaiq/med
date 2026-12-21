// Published, population-level fields only. Node.js 18+: node verify.mjs
const pcent=(x,n)=>100*x/n;
const published={
  citedInRuijin:{summary:"mean",diagnosisYears:[3,4],onsetYears:[5.3,13]},
  originalReview:{diagnosisSummary:"mean",diagnosisYears:[3,4],onsetSummary:"median",onsetYears:[5.3,10.2],separateEstimate:13,separateReference:43,separateHighRisk:true},
  ref43:{doi:"10.1007/s12311-015-0668-6",paperPopulation:"MSA",roleInReviewSensitivity:"MSA-P versus MSA-C"}
};
// In an ordinary closed KM risk set, bringing all prior censors in front
// of all events minimizes S for fixed N, C and D; at that extreme S=(N-C-D)/(N-C).
// This is a necessary count bound, not a reconstruction of event/censor times.
function reachHalf(N,maxObservedEvents){
  const candidates=[];
  for(let C=0;C<=N-maxObservedEvents;C++){
    const risk=N-C;
    if(risk>0 && 2*(risk-maxObservedEvents)<=risk)candidates.push(C);
  }
  const C=candidates[0];
  if(C===undefined)throw new Error("cannot reach one half under the specified range");
  const S=(N-C-maxObservedEvents)/(N-C);
  const S_prev=C>0?(N-C+1-maxObservedEvents)/(N-C+1):null;
  return {minimumPriorCensors:C,minimumSurvivalAtThatBound:S,minimumSurvivalOneFewerCensor:S_prev};
}
const n=59;
const death=19, functionStage=31;
const asPublished={n,death,deathPrint:32.2,deathMedianYears:12,functionStage,functionStagePrint:52.5,functionStageMedianYears:9};
const check={
  countPercentages:{death:pcent(death,n),functionStage:pcent(functionStage,n),matchBothPrinted:([pcent(death,n).toFixed(1),pcent(functionStage,n).toFixed(1)].join("/")===["32.2","52.5"].join("/"))},
  phenotypePartition:[43+16,11+2+3],
  deathMedianClosedKm:reachHalf(n,death),
  functionStageMedianClosedKm:reachHalf(n,functionStage),
  caseIfFewerDeathsAtCrossing:[19,18,17].map(D=>({atMostD:D,bound:reachHalf(n,D).minimumPriorCensors}))
};
if(!check.countPercentages.matchBothPrinted || check.phenotypePartition[0]!==n||check.phenotypePartition[1]!==16||check.deathMedianClosedKm.minimumPriorCensors!==21||check.functionStageMedianClosedKm.minimumPriorCensors!==0)throw new Error("aggregate check failure");
console.log(JSON.stringify({published,asPublished,check},null,2));
