"use strict";
const fs=require("node:fs"), path=require("node:path");
const {zhao2022:z,changzhou2025:c}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function interval(s){const prec=s.split(".")[1].length,d=10**prec,v=Math.round(Number(s)*d);return [(2*v-1)/(2*d),(2*v+1)/(2*d)];}
function normalTwoSided(x){
 let w=x,sum=x;
 for(let i=1;i<40;i++){w *= -x*x*(2*i-1)/(2*i*(2*i+1));sum+=w;}
 return 1-Math.sqrt(2/Math.PI)*sum;
}
const t=interval(z.table2Total.t), p=interval(z.table2Total.p);
const minNormalP=normalTwoSided(t[1]);
const boundsCI=[interval(c.table4.dkas.ciLow),interval(c.table4.dkas.ciHigh)];
const sdX=interval(c.sdDkas),sdY=interval(c.sdOutcome);
const rawCoefficientWindow=[(boundsCI[0][0]+boundsCI[1][0])/2,(boundsCI[0][1]+boundsCI[1][1])/2];
const betaFromWaldCI=[rawCoefficientWindow[0]*sdX[0]/sdY[1],rawCoefficientWindow[1]*sdX[1]/sdY[0]];
const tBeta=interval(c.table4.dkas.beta);
const alpha=z.domainReliability.map(({key,itemCount:n,rAvg,alpha})=>{
 const R=Number(rAvg), a=(n*R)/(1+(n-1)*R);
 return {key,reconstructedStandardizedAlpha:a,roundedMatches:a.toFixed(2)===alpha};
});
function same(a,b){return a.beta===b.beta&&a.p===b.p;}
console.log(JSON.stringify({
 zhao2022:{
  absoluteTWindow:t,pPrintWindow:p,ordinaryStudentTwoSidedLowerFromNormalLimit:minNormalP,
  excessOverPrintedPUpper:minNormalP-p[1],disjoint:minNormalP>p[1],
  standardizedAlphaNumericalControls:alpha
 },
 changzhou2025:{
  strongConfidencePair:{text:c.resultsNarrative.strongConfidence,correspondingTableRow:c.table4.strongConfidence,matchesVeryConcernedTableRow:same(c.resultsNarrative.strongConfidence,c.table4.veryConcerned)},
  dkasPair:{text:c.resultsNarrative.dkas,correspondingTableRow:{beta:c.table4.dkas.beta,p:c.table4.dkas.p},matchesTrainedTableRow:same(c.resultsNarrative.dkas,c.table4.trained)},
  ordinaryWaldAndCommonScoreSetOnly:{
   inferredUnstandardizedDkasBetaAtPublishedCIMidpoint:(Number(c.table4.dkas.ciLow)+Number(c.table4.dkas.ciHigh))/2,
   rawCoefficientWindow,betaFromCIWindow:betaFromWaldCI,tableBetaWindow:tBeta,
   overlap:[Math.max(betaFromWaldCI[0],tBeta[0]),Math.min(betaFromWaldCI[1],tBeta[1])]
  }
 }
},null,2));
