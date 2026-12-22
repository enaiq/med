"use strict";
const primary = { includedReports:85, printedDemographics:84, bySex:[54,30], tableHeaders: [85,85] };
const riskRows = [
  { name:"history of lithiasis", count:21, hundredthsOfPercent:2471 },
  { name:"episodes of pyelonephritis", count:14, hundredthsOfPercent:1647 },
  { name:"history of hydronephrosis", count:9, hundredthsOfPercent:1059 }
];
const locationRows = [
  { name:"renal pelvis", count:48, printedPercent:62.34 },
  { name:"ureter", count:17, printedPercent:22.08 },
  { name:"renal pelvis and ureter", count:10, printedPercent:12.99 },
  { name:"pelvicalyceal system", count:2, printedPercent:2.6 }
];
const sum = ns => ns.reduce((a,b)=>a+b,0);
const match = (k,n,t) => (2*t-1)*n<=20000*k && 20000*k<(2*t+1)*n;
const pct = (k,n) => 100*k/n;
const risk = riskRows.map(r=>{
  const k=r.count, t=r.hundredthsOfPercent, ns=[];
  for(let n=k;n<=Math.floor(20000*k/(2*t-1));n++)if(match(k,n,t))ns.push(n);
  return {...r, matchingPositiveIntegerDenominators:ns,
    anyWithinPrinted84People:ns.some(n=>n<=84),
    using84Percent:pct(k,84),using84Displayed:pct(k,84).toFixed(2),
    using85Percent:pct(k,85),using85Displayed:pct(k,85).toFixed(2)};
});
const d=sum(locationRows.map(r=>r.count));
const location=locationRows.map(r=>({...r,percentageIf77:pct(r.count,d)}));
if(sum(primary.bySex)!==84 || primary.tableHeaders.some(n=>n!==85) || d!==77 ||
  risk.some(x=>x.matchingPositiveIntegerDenominators.length!==1||x.matchingPositiveIntegerDenominators[0]!==85||x.anyWithinPrinted84People))
 throw Error("public count or rounding check failed");
console.log(JSON.stringify({
  doi:"10.3390/jcm14062010", primary, printedAgeYearsRange:[10,84],
  risk, locationRowsDenominatorBySum:d, location,
  convention:"Ordinary nearest rounding at the displayed precision. Numerical compatibility does not identify the authors' actual unit or denominator."
},null,2));
