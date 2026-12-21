"use strict";
const fs=require("node:fs");
const path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const c=x.chinese;
const r=(v,d=9)=>Number(v.toFixed(d));
const cent=s=>Math.round(Number(s)*100);
const interval=(s,min=0,max=1)=>[Math.max(min,(2*cent(s)-1)/200),Math.min(max,(2*cent(s)+1)/200)];
const [iMinLo]=interval(c.iCviMin);
const [uaLo,uaHi]=interval(c.scaleCviUa);
const [aveLo,aveHi]=interval(c.scaleCviAverage);
const q=c.items, ua=[];
for(let u=0;u<=q;u++) if ((2*cent(c.scaleCviUa)-1)*q <= 200*u && 200*u <= (2*cent(c.scaleCviUa)+1)*q) ua.push(u);
const byUA=ua.map(u=>{
  const requiredAverageLo=(u+(q-u)*iMinLo)/q;
  return {allExpertsAgreeItemCount:u,remainingItemCount:q-u,exactUA:r(u/q),
    lowestAverageAtPrintedItemFloor:r(requiredAverageLo),
    separationFromReportedAverageUpper:r(requiredAverageLo-aveHi),
    highestPossibleMeanOfRemainingItemsAtReportedAverageUpper:r((q*aveHi-u)/(q-u)),
    overlapWithPrintedAverageWindow:requiredAverageLo<=aveHi};
});
const [ratioLo,ratioHi]=interval(c.cfaChiSquareDfRatio,0,Infinity);
const rmsea=ratio=>Math.sqrt(Math.max(0,(ratio-1)/(c.n-1)));
const rmseaEnvelope=[rmsea(ratioLo),rmsea(ratioHi)];
const rmseaDisplay=interval(c.cfaRmsea);
const rmsea_control={conditionalSameNAndOrdinaryFormula:c.n,
  estimateAtPrintedRatio:r(rmsea(Number(c.cfaChiSquareDfRatio))),
  roundingEnvelope:rmseaEnvelope.map(v=>r(v)),printedEnvelope:rmseaDisplay,
  allCompatible:rmseaEnvelope[0]>=rmseaDisplay[0]&&rmseaEnvelope[1]<rmseaDisplay[1]};
const o={sameItemAndSameRound:{itemFloor:iMinLo,printedUpperItemRange:interval(c.iCviMax),
    printedUAwindow:[uaLo,uaHi],printedAverageWindow:[aveLo,aveHi],candidates:byUA},
  sameRoundIgnoringTwentyTwoCount:{lowestPossibleAverage:r(iMinLo+(1-iMinLo)*uaLo)},
  cfaPositiveControl:rmsea_control,
  bibliography:{primaryEndPage:c.pages[1],citingReferenceEndPage:x.downstreamBibliography.endPage,
    differenceInLastPage:x.downstreamBibliography.endPage-c.pages[1]}};
if(ua.length!==1||ua[0]!==18||byUA[0].overlapWithPrintedAverageWindow||!rmsea_control.allCompatible||
   o.bibliography.differenceInLastPage!==1) throw Error("Audit expectation failed");
console.log(JSON.stringify(o,null,2));
