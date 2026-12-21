"use strict";
const fs=require("node:fs");
const path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const r=(v,d=9)=>Number(v.toFixed(d));
const near=(x,y,places)=>r(x,places)===y;
const n=x.groupTotals, N=n[0]+n[1], k=n[0]*n[1]/N;
function summarize(val) {
 const m=val.groupMeans, s=val.groupSd, h=.005, delta=Math.abs(m[0]-m[1]);
 const gm=(n[0]*m[0]+n[1]*m[1])/N;
 const calc=(weights,divisor,sgn)=>Math.sqrt((weights[0]*(s[0]+sgn*h)**2+
   weights[1]*(s[1]+sgn*h)**2+k*(delta+sgn*2*h)**2)/divisor);
 const sW=n.map(a=>a-1);
 const sample=[calc(sW,N-1,-1),calc(sW,N-1,1)];
 const anyVarianceConvention=[calc(sW,N,-1),calc(n,N-1,1)];
 const averageWindow=[val.allMean-.05,val.allMean+.05], sdWindow=[val.allSd-.05,val.allSd+.05];
 const lower=(a,b)=>Math.max(a[0],b[0]);const upper=(a,b)=>Math.min(a[1],b[1]);
 return {calculatedGrandMean:r(gm),printedGrandMeanCompatible:lower([gm-h,gm+h],averageWindow)<=upper([gm-h,gm+h],averageWindow),
  sampleSDAtPrintedGroups:r(calc(sW,N-1,0)),sampleSDFullRounding:sample.map(v=>r(v)),
  broadSDFullRounding:anyVarianceConvention.map(v=>r(v)),printedSDFullRounding:sdWindow.map(v=>r(v)),
  sampleSDCompatible:lower(sample,sdWindow)<=upper(sample,sdWindow),
  anyVarianceConventionCompatible:lower(anyVarianceConvention,sdWindow)<=upper(anyVarianceConvention,sdWindow)};
}
const totals=Object.fromEntries(Object.entries(x.outcomes).map(([k,v])=>[k,summarize(v)]));
const z95=1.959963984540054;
const row=x.regression.bpsd, h=.0005;
const lowerWaldEnvelope=[Math.exp(row.b-h-z95*(row.se+h)),Math.exp(row.b+h-z95*(row.se-h))];
const b0=Math.log(row.or),s0=b0/Math.sqrt(row.wald);
const witnessCI=[Math.exp(b0-z95*s0),Math.exp(b0+z95*s0)];
function p2(z) {
 const n=4096,h=z/n;const f=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
 let a=f(0)+f(z); for(let j=1;j<n;j++) a+=(j%2?4:2)*f(j*h); return 1-2*a*h/3;
}
const ciAudit={printedAbstract:row.abstractCI,printedTable:row.tableCI,possibleLogWaldLowerBoundInterval:lowerWaldEnvelope.map(v=>r(v)),
   latentFitExample:{beta:r(b0),SE:r(s0),Wald:r((b0/s0)**2),or:r(Math.exp(b0)),
   pTwoSided:r(p2(Math.abs(b0/s0))),CI:witnessCI.map(v=>r(v))},
   printedTableCompatible:near(b0,row.b,3)&&near(s0,row.se,3)&&near(p2(Math.abs(b0/s0)),row.p,3)&&witnessCI.every((v,i)=>near(v,row.tableCI[i],3)),
   abstractLowerLimitCompatible:row.abstractCI[0]+h>=lowerWaldEnvelope[0]&&row.abstractCI[0]-h<=lowerWaldEnvelope[1]};
const [w0,w1]=x.livingCounts.withPatient,[a0,a1]=x.livingCounts.apartFromPatient;
const pW=w1/(w0+w1), pA=a1/(a0+a1);
const rough={countsInGroups:[w0+a0,w1+a1],pUseWith:r(pW),pUseApart:r(pA),riskRatioApartVsWith:r(pA/pW),
  oddsRatioApartVsWith:r((a1*w0)/(a0*w1)),oddsRatioWithVsApart:r((a0*w1)/(a1*w0))};
const riskExamples=[row.or,x.regression.living.or].map(v=>({oddsRatio:v,syntheticBaselineProbability:.5,
  newProbability:r(v/(1+v)),riskRatio:r(2*v/(1+v))}));
const out={totals,ciAudit,rough,riskExamples,
 living:{printedTableReference:x.regression.living.tableReference,printedTextReference:x.regression.living.textReference,
 reciprocalOfReportedOR:r(1/x.regression.living.or)}};
if(!totals.caregiverAge.printedGrandMeanCompatible||totals.caregiverAge.anyVarianceConventionCompatible||
 !totals.DBDTotal.sampleSDCompatible||!ciAudit.printedTableCompatible||ciAudit.abstractLowerLimitCompatible||
 rough.countsInGroups.some((a,i)=>a!==n[i])||out.living.printedTableReference===out.living.printedTextReference)throw Error("Audit expectation failed");
console.log(JSON.stringify(out,null,2));
