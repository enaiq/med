// Recompute publication-level aggregates; no individual data or external dependencies.
const pct=(x,n)=>100*x/n;
const round=(x,d)=>Number(x.toFixed(d));
const domestic={n:42,sex:[16,26],recurrencePeople:1};
const cases=221, before=20, after=12, allEvents=10+2*4;
const med=4.21, rate=67, fullMean=12;
const medLower=med-.005, rateLower=rate-.5;
const minKnownTime=Math.floor(after/2)*medLower;
const maxImpliedTime=100*after/rateLower;
const fullExpo=cases*fullMean;
const rep={
  domestic:{sumSex:domestic.sex.reduce((a,b)=>a+b,0),total:domestic.n,crudeConditionalPercent:round(pct(domestic.recurrencePeople,domestic.n),8)},
  olmsted:{
    nCases:cases, beforeIndexPeople:before, afterIndexPeople:after, afterIndexEvents:allEvents,
    beforeIndexPercent:round(pct(before,cases),8),afterIndexPercent:round(pct(after,cases),8),
    minimumOfSixTimeIntervals:round(minKnownTime,8),maximumImpliedFirstEventExposure:round(maxImpliedTime,8),
    firstEventLowerExceedsRateImpliedUpper:minKnownTime>maxImpliedTime,
    nominalExposureFromMean:fullExpo,
    firstEventsPer100Nominal:round(pct(after,fullExpo),8),allEventsPer100Nominal:round(pct(allEvents,fullExpo),8),
    printedAgeMean:65.6,printedAgeRange:[.07,29.93],printedFollowupRange:[.07,29.93],meanAbovePrintedMaximum:65.6>29.93
  }
};
if(rep.domestic.sumSex!==rep.domestic.total||!rep.olmsted.firstEventLowerExceedsRateImpliedUpper||!rep.olmsted.meanAbovePrintedMaximum)throw Error("verified arithmetic lost");
console.log(JSON.stringify(rep,null,2));
