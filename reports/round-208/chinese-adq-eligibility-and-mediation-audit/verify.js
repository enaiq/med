"use strict";
const fs=require("node:fs"),path=require("node:path");
const {jmdh2023:x}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function span(s){const k=s.split(".")[1].length,d=10**k,c=Math.round(Number(s)*d);return [(2*c-1)/(2*d),(2*c+1)/(2*d)];}
const n=x.n, pAge=x.resultsAge, a=Number(pAge.shareAtOrBelowPercent.replace(".",""));
const loNum=(2*a-1)*n, hiNum=(2*a+1)*n, shareDen=2000;
const candidates=[];
for(let q=0;q<=n;q++){if(q*shareDen>=loNum&&q*shareDen<hiNum)candidates.push(q);}
const meanLo=span(pAge.mean)[0],sdHi=span(pAge.sd)[1],varianceUpper=sdHi**2;
const m=meanLo-x.abstractAgeMax;
const bound=V=>n*V/(V+m*m);
const populationUpperCount=bound(varianceUpper),sampleUpperCount=bound(varianceUpper*(n-1)/n);
const d=x.mediationNarrative, product=Number(d.knowledgeToAdqB)*Number(d.adqToBehaviorB), point=Number(d.indirectPoint), upper=Number(d.ci[1]);
const items=x.adq.domainItemCounts.reduce((a,b)=>a+b,0);
console.log(JSON.stringify({
 cohort:{n,abstractMaximumAge:x.abstractAgeMax,methodsMinimumAge:x.methodsAgeMin,reportedMean:Number(pAge.mean),reportedSD:Number(pAge.sd),
   countsPossibleAtOrBelow64:candidates,complementAbove64:candidates.map(q=>n-q),
   countRoundingWindow:[loNum/shareDen,hiNum/shareDen],
   sameCohortMomentOnly:{leastAllowedMean:meanLo,greatestAllowedSD:sdHi,populationVarianceUpper:varianceUpper,
     conservativeUpperRealCountAtOrBelow20:populationUpperCount,conditionalUpperIntegerCountAtOrBelow20:Math.floor(populationUpperCount),
     conservativeLowerIntegerCountAbove20:n-Math.floor(populationUpperCount),
     ifUsualSampleSDUpperRealCountAtOrBelow20:sampleUpperCount,ifUsualSampleSDLowerIntegerCountAbove20:n-Math.floor(sampleUpperCount)}
 },
 adq:{itemCount:items,reconstructedRange:[items*x.adq.minimumPointsEach,items*x.adq.maximumPointsEach]},
 mediationNarrative:{point,printedCI:d.ci.map(Number),gapFromPrintedUpper:Number((point-upper).toFixed(4)),pathProduct:product,roundedPathProduct:product.toFixed(2)}
},null,2));
