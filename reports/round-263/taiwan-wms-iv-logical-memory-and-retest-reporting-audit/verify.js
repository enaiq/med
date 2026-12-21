"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const f=y=>Number(y.toFixed(6)), h=.5*10**(-x.table3.meanDecimals);
const rows=x.table3.rows.map(z=>{
  const D=z.visit2-z.visit1;
  const fromVisitMeans=[f(D-2*h),f(D+2*h)];
  const fromChangeField=[f(z.printedMeanChange-h),f(z.printedMeanChange+h)];
  const intervalCenter=f((z.printedRCIp95[0]+z.printedRCIp95[1])/2);
  const fromRCIcenter=[f(intervalCenter-h),f(intervalCenter+h)];
  const lower=Math.max(fromVisitMeans[0],fromChangeField[0],fromRCIcenter[0]);
  const upper=Math.min(fromVisitMeans[1],fromChangeField[1],fromRCIcenter[1]);
  return {group:z.group,outcome:z.outcome,fromVisitMeans,fromChangeField,printedRCIcenter:intervalCenter,
    fromRCIcenter,rangesHaveCommonValue:lower<=upper,necessarySeparationIfDisjoint:f(Math.max(0,lower-upper))};
});
console.log(JSON.stringify({
  sampleClosure:{table2N:x.table2.analysisN,table3GroupTotal:x.table3.mildN+x.table3.moderateSevereN,paperCompletePairs:x.population.completePairs},
  table2ValuesAboveAbstractBound:Object.entries(x.table2.printedD)
    .filter(([_,v])=>v-.005>=x.table2.abstractUpperForD).map(([term,d])=>({term,d,minUnderOrdinaryTwoDigitRounding:f(d-.005)})),
  table3SamePairsUnweightedArithmetic:rows
},null,2));
