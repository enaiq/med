"use strict";
const fs=require("node:fs"),path=require("node:path");
const {li2019:l,zhang2025:z}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const obj=a=>Object.fromEntries(a.domainOrder.map((d,i)=>[d,a.orderedAlphas[i]]));
const ch=obj(l.abstractChinese), en=obj(l.abstractEnglish);
const diff=Object.keys(ch).filter(x=>ch[x]!==en[x]);
const q=z.domains.find(x=>x.key==="positive_social_comfort");
const hp=s=>BigInt(s.replace(".",""));
const ceilDiv=(x,y)=>(x+y-1n)/y;
function support(printed,base,denominator){
 const v=hp(printed);
 const lo=(2n*v-1n)*BigInt(base),hi=(2n*v+1n)*BigInt(base),d=BigInt(denominator);
 const first=Number(ceilDiv(lo,d)),stop=Number(ceilDiv(hi,d));
 return Array.from({length:Math.max(0,stop-first)},(_,i)=>first+i);
}
const meanTotals=support(q.displayedMean,z.cohortN,200);
const totalPossible=z.cohortN*q.maximum;
const absTotals=support(z.positiveSocialComfortRateAbstract,totalPossible,20000);
const bodyTotals=support(z.positiveSocialComfortRateBody,totalPossible,20000);
const sameDisplayedMeanAndAbstractRate=absTotals.filter(x=>meanTotals.includes(x));
const exactExample=sameDisplayedMeanAndAbstractRate[Math.floor(sameDisplayedMeanAndAbstractRate.length/2)];
const roundedMeanThenRate=Number(q.displayedMean)*100/q.maximum;
const decimals=(x)=>x.toFixed(2);
const combineMean=z.domains.reduce((a,v)=>a+hp(v.displayedMean),0n);
console.log(JSON.stringify({
 li2019:{chineseDomainAlpha:ch,englishDomainAlpha:en,domainsWithDifferentOrdinalAssignments:diff,sharedTotalAlpha:l.totalAlpha},
 zhang2025:{
  maximumSum:z.domains.reduce((a,v)=>a+v.maximum,0),
  itemCountFromDomainMaxima:z.domains.reduce((a,v)=>a+v.maximum,0)/z.pointsPerItemMax,
  meanSum:decimals(Number(combineMean)/100),
  displayedMeanCompatibleGrandScoreTotals:meanTotals,
  directAbstractRateCompatibleGrandScoreTotals:absTotals,
  directBodyRateCompatibleGrandScoreTotals:bodyTotals,
  bothDirectRateWindowsCompatibleGrandScoreTotals:absTotals.filter(x=>bodyTotals.includes(x)),
  bothDisplayedMeanAndAbstractRateGrandScoreTotals:sameDisplayedMeanAndAbstractRate,
  roundedMeanThenRate:{unrounded:roundedMeanThenRate,display:decimals(roundedMeanThenRate)},
  exactExample:{
   grandScoreTotal:exactExample,underlyingMean:exactExample/z.cohortN,
   meanPrint:decimals(exactExample/z.cohortN),
   rawRate:100*exactExample/totalPossible,abstractCompatibleRatePrint:decimals(100*exactExample/totalPossible)
  }
 }
},null,2));
