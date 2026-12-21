"use strict";
const fs=require("node:fs"),path=require("node:path");
const {cai2017:a,bmc2019:b}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const interval=s=>{const d=10**s.split(".")[1].length,o=Math.round(Number(s)*d);return [(2*o-1)/(2*d),(2*o+1)/(2*d)];};
function absoluteSingleUpper(r,n){return r/(1-(1-r)/n);}
const icc=a.printedReliability.map(({role,pearson,singleMixedICC})=>{
 const rHi=interval(pearson)[1],iccLo=interval(singleMixedICC)[0];
 const known=absoluteSingleUpper(rHi,a.pairedN),general=absoluteSingleUpper(rHi,a.cautiousMinimumPairs);
 return {role,maxPearsonForRounding:rHi,minPublishedICCRounding:iccLo,upperSingleConsistency:rHi,
  upperSingleAbsoluteWithStatedN:known,upperSingleAbsoluteForAnyNAtLeast3:general,
  exceedsBothSingleICCUpperBounds:iccLo>general&&iccLo>known};
});
const scaled=(v,c)=>v.reduce((a,y,j)=>a+y*c[j],0);
function sumScore(o,c,offset=0){
 const p=Number(o.domainMeans[0]),n=c.reduce((a,b)=>a+b,0),mw=o.domainMeans.map(interval);
 const direct=scaled(o.domainMeans.map(Number),c)-offset*n;
 const win=[scaled(mw.map(v=>v[0]),c)-offset*n,scaled(mw.map(v=>v[1]),c)-offset*n];
 const printed=interval(o.reportedTotal);
 const overlap=[Math.max(win[0],printed[0]),Math.min(win[1],printed[1])];
 return {itemCounts:c,offsetRemovedPerItem:offset,point:direct,expectedTotalWindow:win,
  printedTotalWindow:printed,visiblePrecisionOverlap:overlap[1]>overlap[0]?overlap:null};
}
console.log(JSON.stringify({
 cai2017:{pairedN:a.pairedN,balancedTwoOccasionOriginalScaleOnly:icc,reportedAlpha:a.alpha},
 bmc2019:{
   staffAsOriginalDomainsAndOneToSix:sumScore(b.staff,b.staff.originalDomainItems),
   staffAsChineseDomainsAndOneToSix:sumScore(b.staff,b.staff.chineseDomainItems),
   staffAsChineseDomainsWithOnePointPerItemRemoved:sumScore(b.staff,b.staff.chineseDomainItems,1),
   residentsAsChineseDomainsAndOneToSix:sumScore(b.residents,b.residents.chineseDomainItems)
 }
},null,2));
