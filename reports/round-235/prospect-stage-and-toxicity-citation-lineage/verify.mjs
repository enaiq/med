import { readFileSync } from "node:fs";

export function verify(d) {
  const {trial:t, consensus:c, control:v, context:x}=d;
  const sum=ns=>ns.reduce((x,y)=>x+y,0);
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const round=x=>+x.toFixed(6);
  const eligible=(w)=>t.clinicalEligibility.some(k=> {
    const m=/^cT(\d) N(.+)$/.exec(k);
    return +m[1]===w.t && (m[2]==="+" ? /^N[1-9]/.test(w.n) : w.n==="N"+m[2]);
  });
  const witnessAcceptedByPrintedT1to3N1 = c.witness.t>=1 && c.witness.t<=3 && c.witness.n==="N1";
  const diffs=t.grade3OrHigherPercent.map(({window,percent:[a,b]})=>({
    window,
    diffExperimentMinusControlPercentagePoints:round(a-b),
    oneDecimalRoundingClosure:[round(a-.05-(b+.05)),round(a+.05-(b-.05))]
  }));
  const out={
    stage:{witness:c.witness,witnessAcceptedByPrintedT1to3N1,witnessAcceptedByPrimaryEligibility:eligible(c.witness),controlEchoesPrimaryEligibility:eq(v.clinicalEligibility,t.clinicalEligibility)},
    toxicity:{diffs,oppositeDirectionsEvenAtOneDecimalLimits:diffs[0].oneDecimalRoundingClosure[0]>0&&diffs[1].oneDecimalRoundingClosure[1]<0},
    randomization:{randomizedTotal:sum(t.randomized),startedTotal:sum(t.startedPrimaryPerProtocol),gapByArm:t.randomized.map((n,i)=>n-t.startedPrimaryPerProtocol[i]),gapTotal:sum(t.randomized)-sum(t.startedPrimaryPerProtocol),printedCountsAreStartedPrimaryPerProtocol:eq(x.englishLabeledRandomized,t.startedPrimaryPerProtocol)&&eq(x.chineseLabeledRandomized,t.startedPrimaryPerProtocol),printedCountsAreRandomized:eq(x.chineseLabeledRandomized,t.randomized)},
    timeToEvent:{dfsConfidenceUpperMinusNoninferiorityMargin:round(t.dfs.ci[1]-t.dfs.noninferiorityMargin),wholeDeathEstimate:t.os.hr,supplementAndTranslationDeathLabelMatchesDfsHR:x.englishLabeledDeathHR===t.dfs.hr&&x.chineseLabeledDeathHR===t.dfs.hr,supplementAndTranslationDeathLabelMatchesOsHR:x.chineseLabeledDeathHR===t.os.hr,controlDfsMatches:["hr","ciLevel","ci","noninferiorityP","fiveYearPercent","event"].every(k=>eq(v.dfs[k],t.dfs[k]))},
    positiveControls:{startedGroupSumMatchesWeng:sum(t.startedPrimaryPerProtocol)===v.startedTotal&&eq(t.startedPrimaryPerProtocol,v.startedPerProtocol),noProtocolCountMatches:eq(t.noProtocolTreatment,t.randomized.map((n,i)=>n-t.startedPrimaryPerProtocol[i]))}
  };
  if(!out.stage.witnessAcceptedByPrintedT1to3N1||out.stage.witnessAcceptedByPrimaryEligibility||!out.stage.controlEchoesPrimaryEligibility||!out.toxicity.oppositeDirectionsEvenAtOneDecimalLimits||out.randomization.randomizedTotal!==1194||out.randomization.startedTotal!==1128||out.randomization.gapTotal!==66||!out.randomization.printedCountsAreStartedPrimaryPerProtocol||out.randomization.printedCountsAreRandomized||out.timeToEvent.dfsConfidenceUpperMinusNoninferiorityMargin!==-.15||!out.timeToEvent.supplementAndTranslationDeathLabelMatchesDfsHR||out.timeToEvent.supplementAndTranslationDeathLabelMatchesOsHR||!out.timeToEvent.controlDfsMatches||!Object.values(out.positiveControls).every(Boolean))throw Error("Published-field check failed");
  return out;
}

if (process.argv[1]) {
  const d=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
  console.log(JSON.stringify(verify(d),null,2));
}
