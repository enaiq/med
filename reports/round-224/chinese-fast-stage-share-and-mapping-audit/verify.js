"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function pctCandidates(n,tenths){
 // Compare with the exact one-decimal rounding window on a percent scale.
 return Array.from({length:n+1},(_,q)=>q).filter(q=>{
  const v=2000*q;return n*(2*tenths-1)<=v&&v<n*(2*tenths+1);
 });
}
const n=x.macao.n,t=x.macao.printedPercentTenths;
const macao={
 denominatorsAll:Object.fromEntries(Object.entries(t).map(([k,v])=>[k,pctCandidates(n,v)])),
 allStage7CountCandidatesAtMostN:[],
 neighborAtN:[56,57].map(k=>({n,k,pct:100*k/n}))
};
for(let i=1;i<=n;i++){for(const k of pctCandidates(i,t.fast7))macao.allStage7CountCandidatesAtMostN.push({n:i,k,pct:100*k/i});}
const mainland=x.mainland,T=mainland.maxMMSE;
const maxima=Object.values(mainland.publishedScoreBoundaries).flatMap(c=>c.map((limit,i)=>({grade:i+2,limit,ratio:(i+1)/(T-limit)})));
const width=Math.max(...maxima.map(k=>k.ratio)),r=v=>+v.toFixed(8);
const waves=mainland.studyWaves.map(s=>{
 const lowerMMSE=s.mmseMean-.005;
 const lowerGrade=s.stageMean-.005;
 const upperWithCodesOneToSix=1+width*(T-lowerMMSE);
 return {ordinalSurvey:s.ordinalSurvey,lowerMMSE:r(lowerMMSE), lowerGrade:r(lowerGrade),upperWithCodesOneToSix:r(upperWithCodesOneToSix),upperWithCodesTwoToSeven:r(upperWithCodesOneToSix+1),separationWithCodesOneToSix:r(lowerGrade-upperWithCodesOneToSix)};
});
if(macao.denominatorsAll.fast7.length||macao.denominatorsAll.female.join(",")!=="53"||macao.denominatorsAll.BPSD.join(",")!=="32")throw Error("fixed denominator");
if(macao.allStage7CountCandidatesAtMostN.map(z=>z.k+"/"+z.n).join(",")!=="47/67,54/77")throw Error("varying denominator");
if(width!==.4||waves[0].separationWithCodesOneToSix!==.101||waves[1].separationWithCodesOneToSix>0||waves[2].separationWithCodesOneToSix>0)throw Error("conditional coding");
console.log(JSON.stringify({macao,conditionalMainland:{allowCutPointInWorseStage:true,maxSlope:width,maxima,waves}},null,2));
