"use strict";
const fs=require("node:fs"), path=require("node:path");
const {hung2022:h,sung2021:s}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const interval=x=>{
 const dec=x.slice(x.indexOf(".")+1).length, d=10**dec, m=Math.round(Number(x)*d);
 return [(2*m-1)/(2*d),(2*m+1)/(2*d)];
};
const within=(x,w)=>x>=w[0]&&x<w[1], integers=([lo,hi])=>Array.from({length:Math.max(0,Math.ceil(hi)-Math.ceil(lo))},(_,i)=>Math.ceil(lo)+i);
const sample=h.sample, v=h.chosenFourDimensionalRasch, a=interval(v.aic), b=interval(v.bic), l=interval(v.printedLikelihoodValue);
const spanK=(mult)=>[(a[0]-mult*l[1])/2,(a[1]-mult*l[0])/2];
const ksByPrintedLabel=spanK(1), ksByMinusLog=spanK(2); 
const k=integers(ksByMinusLog)[0];
const base=2*Number(v.printedLikelihoodValue);
const nWindow=[Math.exp((b[0]-2*l[1])/k),Math.exp((b[1]-2*l[0])/k)];
const nCandidates=integers(nWindow);
const implied=Object.fromEntries([sample.abstractCompleted,sample.methodsValid,sample.invited].map(n=>[n,base+k*Math.log(n)]));
const flowInterval=interval(sample.printedIncompletePercent).map(x=>sample.invited*x/100);
const groupSum=Object.values(sample.adultGroupCounts).reduce((q,x)=>q+x,0);
const truncStep=10**-sample.printedIncompletePercent.split(".")[1].length;
const rawTruncationCountInterval=[Number(sample.printedIncompletePercent),Number(sample.printedIncompletePercent)+truncStep].map(x=>sample.invited*x/100);
const standardFitRatio=interval(s.dwlsFitItems.chiSquarePerDf), printedRMSEA=interval(s.dwlsFitItems.rmsea);
const rmsea=x=>Math.sqrt(Math.max(0,(x-1)/(s.complete-1)));
console.log(JSON.stringify({
  hung2022:{
    studyFlow:{invited:sample.invited,initialSubgroupSum:groupSum,abstractCompleted:sample.abstractCompleted,methodsValid:sample.methodsValid,
      missedIf410:sample.invited-sample.methodsValid,missedIf401:sample.invited-sample.abstractCompleted,
      incompletePercentIf410:100*(sample.invited-sample.methodsValid)/sample.invited,
      incompletePercentIf401:100*(sample.invited-sample.abstractCompleted)/sample.invited,
      nearestOneDecimalCountInterval:flowInterval,nearestOneDecimalCandidates:integers(flowInterval),
      truncationCandidates:integers(rawTruncationCountInterval)
    },
    likelihood:{kIntervalIfLabelLiteral:ksByPrintedLabel,kCandidatesIfLabelLiteral:integers(ksByPrintedLabel),
      kIntervalIfMinusLogLikelihood:ksByMinusLog,kCandidatesIfMinusLogLikelihood:integers(ksByMinusLog),
      predictedAIC:base+2*k,predictedBICAtEachPrintedN:implied,nIntervalRoundedConservative:nWindow,nCandidates,
      n410Check:within(implied[sample.methodsValid],b)
    },
    shortFormItemsFromFourDomains:h.shortFormItemsByDomain.reduce((q,x)=>q+x,0)
  },
  sung2021:{
    observedResponsePercent:100*s.complete/s.recruited,
    dimensionItemCount:s.dkasItemsByDomain.reduce((q,x)=>q+x,0),
    maximumPoints:s.maximumPointsPerItem*s.dkasItemsByDomain.reduce((q,x)=>q+x,0),
    ordinarySameStatisticOnly:{chiSquarePerDfInterval:standardFitRatio,ordinaryRMSEAInterval:standardFitRatio.map(rmsea),
      reportedRMSEAInterval:printedRMSEA,requiredChiSquarePerDfInterval:printedRMSEA.map(x=>1+(s.complete-1)*x*x)}
  }
},null,2));
