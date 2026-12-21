"use strict";
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const x=JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const span=s=>{
  const z=Number(s),h=.5*10**(-s.split(".")[1].length);
  return [z-h,z+h];
};
const corr=x.correlations.targets.map(a=>{
  const w=span(a.abstract),b=span(a.mainText);
  const closedGap=Math.max(0,b[0]-w[1],w[0]-b[1]);
  return {target:a.label,printedAbstract:a.abstract,printedBody:a.mainText,pAbstract:a.abstractThreshold,pBody:a.bodyThreshold,
     abstractRoundingBin:w,bodyRoundingBin:b,roundedBinGap:closedGap,
     abstractHasPearsonCompatibleValue:w[0]<=1&&w[1]>=-1,bodyHasPearsonCompatibleValue:b[0]<=1&&b[1]>=-1,
     abstractDistanceToPearsonDomain:Math.max(0,w[0]-1,-1-w[1])};
});
const row=x.screening;
const z={groupCountCheck:{sum:x.series.PD+x.series.AD+x.series.HC,printed:x.series.total},
    method:x.correlations.specifiedMethod,positiveControlAgreement:corr.filter(a=>a.target!=="ADLs"&&a.roundedBinGap===0).length,correlations:corr,
    cdr:{rule:row.excludedBelow,printedMean:row.printedMean,printedSD:row.printedSD,printedADN:row.ADTableHeaderN,meanBin:span(row.printedMean),conditionalGap:row.excludedBelow-span(row.printedMean)[1],premise:"Same scale and same eligibility rule apply to values averaged in the AD column."}};
if(z.groupCountCheck.sum!==z.groupCountCheck.printed || z.positiveControlAgreement!==2 ||
   z.correlations[0].abstractHasPearsonCompatibleValue || !z.correlations[0].bodyHasPearsonCompatibleValue ||
   !(z.cdr.conditionalGap>0)) throw Error("local source transcription check");
console.log(JSON.stringify(z,null,2));
