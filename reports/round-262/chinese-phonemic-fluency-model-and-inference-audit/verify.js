"use strict";
const fs=require("node:fs"), path=require("node:path");
const input=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function integral(a,b,f) {
  const m=8192, h=(b-a)/m;
  let s=f(a)+f(b);
  for(let i=1;i<m;i++) s+=(i%2?4:2)*f(a+i*h);
  return h*s/3;
}
function pT(t,df) {
  const f=a=>Math.pow(Math.cos(a),df-1);
  return integral(Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2,f)/integral(0,Math.PI/2,f);
}
const f=(x,d=9)=>Number(x.toFixed(d));
const g=input.comparisonGuide;
function fractionCounts(n,printed,places) {
  const scale=10**places;
  return Array.from({length:n+1},(_,k)=>k).filter(k=>Math.floor(100*k*scale/n+0.5)===printed*scale);
}
const positives=fractionCounts(g.groupTotals.probableAD,g.printedSensitivity,g.percentagePlaces);
const negatives=fractionCounts(g.groupTotals.probableSIVD,g.printedSpecificity,g.percentagePlaces);
const aggregateLRCandidates=positives.flatMap(tp=>negatives.map(tn=>(tp/g.groupTotals.probableAD)/(1-tn/g.groupTotals.probableSIVD))).map(x=>f(x));
const fromPrintedRates=(g.printedSensitivity/100)/(1-g.printedSpecificity/100);
const t3=input.mandarinClinical.table3;
const A=t3.cases,B=t3.controls,d=B.mean-A.mean,half=0.5*10**(-t3.summaryDecimals);
const dMin=Math.max(0,d-2*half),dfPooled=A.n+B.n-2,dfSafeWelch=Math.min(A.n-1,B.n-1);
function welchSE(a,b) {return Math.sqrt(a*a/A.n + b*b/B.n);}
function pooledSE(a,b) {return Math.sqrt(((A.n-1)*a*a+(B.n-1)*b*b)/dfPooled*(1/A.n+1/B.n));}
const va=A.sd*A.sd/A.n,vb=B.sd*B.sd/B.n;
const dfW=(va+vb)**2/(va**2/(A.n-1)+vb**2/(B.n-1));
const tW=d/welchSE(A.sd,B.sd),tP=d/pooledSE(A.sd,B.sd);
const upperWelch=pT(dMin/welchSE(A.sd+half,B.sd+half),dfSafeWelch);
const upperPooled=pT(dMin/pooledSE(A.sd+half,B.sd+half),dfPooled);
const T=input.mandarinClinical.table4;
const a=T.cases.positive,b=T.cases.n-a,c=T.controls.positive,e=T.controls.n-c;
const chi=(a+b+c+e)*(a*e-b*c)**2/((a+b)*(c+e)*(a+c)*(b+e));
const pearsonP1=2/Math.sqrt(2*Math.PI)*integral(Math.sqrt(chi),10,x=>Math.exp(-(x*x)/2));
console.log(JSON.stringify({
  tierneySameGroupsCompleteIntegerAssumption:{compatibleTruePositiveCount:positives,compatibleTrueNegativeCount:negatives,exactRateLRCandidates:aggregateLRCandidates,
    lrFromPublishedRates:f(fromPrintedRates), roundedLRFromPublishedRates:f(fromPrintedRates,1), printedLR:g.printedLRPositive},
  mandarinTable3OrdinaryTwoSidedAssumption:{printedP:t3.printedP,
    welch:{t:f(tW),df:f(dfW),p:f(pT(tW,dfW)),conservativeRoundingUpperP:f(upperWelch)},
    pooled:{t:f(tP),df:dfPooled,p:f(pT(tP,dfPooled)),conservativeRoundingUpperP:f(upperPooled)}},
  mandarinTable4PearsonPositiveControl:{chiSquare:f(chi),df:1,p:f(pearsonP1),printedP:T.printedP}
},null,2));
