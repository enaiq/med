"use strict";
// Offline: node verify.js | diff - results.json
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const nx=x.cohort, e=x.decimalHalfUnit;
const fixed=y=>Number(y.toFixed(12));
function wt(row){
  const m=(nx.maleN*Number(row.menMean)+nx.femaleN*Number(row.womenMean))/(nx.maleN+nx.femaleN);
  const total=Number(row.totalMean);
  const W=[m-e,m+e], P=[total-e,total+e];
  return {weightedReportedGroupMeans:fixed(m),weightedInterval:W.map(fixed),printedOverallMean:total,printedOverallInterval:P.map(fixed),roundingWindowsOverlap:W[0]<=P[1]&&P[0]<=W[1],nearestIntervalGap:fixed(Math.max(0,P[0]-W[1],W[0]-P[1]))};
}
function integral(f,a,b){
 const n=20000, h=(b-a)/n; let s=f(a)+f(b);
 for(let j=1;j<n;j++)s+=(j%2?4:2)*f(a+j*h);
 return h*s/3;
}
function tTail(t,df){
 const f=z=>Math.max(0,Math.cos(z))**(df-1);
 return integral(f,Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2)/integral(f,0,Math.PI/2);
}
const ed=x.table3.regressors.education;
const t=Math.abs(Number(ed.B)/Number(ed.SE));
const tMax=(Math.abs(Number(ed.B))+e)/(Number(ed.SE)-e);
const dfFull=nx.n-4, dfWide=nx.n; // no ordinary coefficient test can have more df than n
const overallLowerP=tTail(tMax,dfWide);
const pos={};
for(const g of ["age","gender"]){
 const p=x.table3.regressors[g];
 pos[g]={t:fixed(Number(p.B)/Number(p.SE)),centralTwoSidedP:fixed(tTail(Number(p.B)/Number(p.SE),dfFull))};
}
console.log(JSON.stringify({
  demographicRounding:{age:wt(x.table1.age),education:wt(x.table1.education),genderGroupTotal:nx.maleN+nx.femaleN,ageBinTotal:x.table1.ageBinTotals.reduce((a,b)=>a+b,0),educationBinTotal:x.table1.educationBinTotals.reduce((a,b)=>a+b,0)},
  wordListMemoryEducation:{centralT:fixed(t),maximumTRounding:fixed(tMax),ordinaryDFUsingThreePredictorsAndIntercept:dfFull,centralTwoSidedP:fixed(tTail(t,dfFull)),conservativeMaxDF:dfWide,conservativeLowerP:{twoSided:fixed(overallLowerP),oneSided:fixed(overallLowerP/2)},reportedStarThreshold:Number(x.table3.pLegend["***"].slice(1))},
  wordListMemorySingleStarControls:pos
},null,2));
