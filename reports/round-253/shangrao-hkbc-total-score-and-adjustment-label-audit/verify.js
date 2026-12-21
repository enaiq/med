"use strict";
// Offline checking: node verify.js | diff - results.json
const fs=require("node:fs");
const path=require("node:path");
const d=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const fixed=(x)=>Number(x.toFixed(3));
const r=(x)=>Number(x.toFixed(7));
const n0=d.groups.nonEDS, n1=d.groups.PSR_EDS, n2=d.groups.HSP;
const groups=Object.keys(d.groups);
const lines={};
for(const g of groups) {
  const [mean1,sd1]=d.hkbcTotalScore.abstractAndResults[g];
  const [mean2,sd2]=d.hkbcTotalScore.table2[g];
  lines[g]={n:d.groups[g],meansMatch:mean1===mean2,sdDifferenceTableMinusText:fixed(sd2-sd1)};
}
function fits(printed,num,den){
  const k=Math.round(printed*1000);
  return (2*k-1)*den<=2000*num && 2000*num<(2*k+1)*den;
}
const z=1.95996398454;
function wald(a,b,n){
  const OR=b*(n0-a)/(a*(n-b));
  const s=Math.sqrt(1/a+1/(n0-a)+1/b+1/(n-b));
  return [Math.exp(Math.log(OR)-z*s),Math.exp(Math.log(OR)+z*s)].map(fixed);
}
const p=d.table5CrudeORs.PSR_EDS, h=d.table5CrudeORs.HSP;
let candidates=0, matchesAllCIEndpoints=0, reproduced=[];
for(let a=1;a<n0;a++) for(let b=1;b<n1;b++){
  if(!fits(p.OR,b*(n0-a),a*(n1-b)))continue;
  for(let c=1;c<n2;c++){
    if(!fits(h.OR,c*(n0-a),a*(n2-c)))continue;
    candidates++;
    const first=wald(a,b,n1), second=wald(a,c,n2);
    if(first[0]===p.CI[0]&&first[1]===p.CI[1]&&second[0]===h.CI[0]&&second[1]===h.CI[1]) matchesAllCIEndpoints++;
    reproduced.push({first:[r(b*(n0-a)/(a*(n1-b))),first],second:[r(c*(n0-a)/(a*(n2-c))),second]});
  }
}
console.log(JSON.stringify({
  cohorts:{recruited:d.recruited,excluded:d.excludedSubgroupN,analyzedFromFlow:d.recruited-d.excludedSubgroupN,analyzedFromThreeGroups:n0+n1+n2,printedThreeGroupAnalysis:d.analyzed},
  totalScoreComparison:lines,
  modelLabels:{proseLists:d.table5Role.bodyMentionsTogether,tableModel1:d.table5Role.models[1]},
  crudeModelCheck:{assumption:"all three published n, one unweighted binary outcome, ordinary crude odds and log-Wald CI",aggregateMathematicalCandidates:candidates,matchingBothPrintedORsAndAllFourCIEndpoints:matchesAllCIEndpoints,candidateRecomputedORsAndCIs:reproduced}
},null,2));
