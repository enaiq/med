import {readFileSync} from 'node:fs';

function run(input) {
  const s=input.sources,J=s.journal2013.observed,M=s.med2013.observed,E=s.europeanResults.observed,C=s.domesticFormal2015.observed;
  const total=(a)=>a.reduce((x,y)=>x+y,0);
  const check=(v,label)=>{if(!v)throw Error(label);};
  const nearest=(a,b)=>Math.floor((200*a+b)/(2*b));
  const randomTotal=E.randomizedBriv+E.randomizedPlacebo,adultTotal=total(E.ageGroupTotals18Plus);
  const dispo=[E.stoppedStudyDrugToxicityBriv,E.stoppedStudyDrugToxicityPlacebo];
  check(randomTotal===J.randomized&&adultTotal===randomTotal&&E.under18===0,"published adult and random totals");
  check(JSON.stringify(dispo)===JSON.stringify([J.briv,J.placebo])&&JSON.stringify(dispo)===JSON.stringify([M.briv,M.placebo]),"independently printed count pair");
  const percentages=[nearest(dispo[0],E.randomizedBriv),nearest(dispo[1],E.randomizedPlacebo)];
  check(percentages[0]===M.brivPc&&percentages[1]===M.placeboPc&&percentages[0]===J.brivPc&&percentages[1]===J.placeboPc,"rounded percentages on registered randomized arm sizes");
  check(E.stage==="Final"&&E.prematureEnd===false&&E.globalEnd==="2011-11-15","overall trial status fields");
  check(C.randomized===J.randomized&&C.unqualifiedHazardRatio===J.osHRAdjusted&&C.unqualifiedHazardRatio!==J.osHRPrimary,"domestic follow-on study identity and hazard-ratio roles");
  return {
    id:input.id,
    study:input.trial,
    registeredRandomized:randomTotal,
    registeredAdults:adultTotal,
    registeredArmSizes:[E.randomizedBriv,E.randomizedPlacebo],
    participantDispositionCounts:dispo,
    participantDispositionCountTotal:total(dispo),
    referencePercentagesOnRandomizedArms:percentages,
    unitComparison:{media:M.level,journal:J.discontinuationLevel,euOverallStatus:{stage:E.stage,prematureEnd:E.prematureEnd,globalEnd:E.globalEnd}},
    primaryHazardRatio:{value:J.osHRPrimary,interval:J.primaryCI,p:J.primaryP},
    adjustedHazardRatio:{value:J.osHRAdjusted,interval:J.adjustedCI,p:J.adjustedP},
    domesticPrintedHazardRatio:C.unqualifiedHazardRatio
  };
}

const data=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(run(data),null,2)+"\n");
