"use strict";
const fs=require("node:fs"), path=require("node:path");
const {wang2018:w}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const interval=s=>{const d=10**s.split(".")[1].length,m=Math.round(Number(s)*d);return [(2*m-1)/(2*d),(2*m+1)/(2*d)];};
const inside=(x,[l,h])=>x>=l&&x<h;
const floorRange=a=>a.length?[Math.min(...a),Math.max(...a)]:[];
function binary(row){
 const {n,mean,sd}=row, mWin=interval(mean),sWin=interval(sd),poss=[];
 for(let k=0;k<=n;k++){
   const p=k/n;if(!inside(p,mWin))continue;
   const s0=Math.sqrt(p*(1-p)),s1=s0*Math.sqrt(n/(n-1));
   poss.push({k,s0,s1,se:s1/Math.sqrt(n)});
 }
 return {
  n,meanCountRange:floorRange(poss.map(v=>v.k)),
  sampleSDRange:floorRange(poss.map(v=>v.s1)),
  sampleSERange:floorRange(poss.map(v=>v.se)),
  countRangeWithPrintedSDAsSample:floorRange(poss.filter(v=>inside(v.s1,sWin)).map(v=>v.k)),
  countRangeWithPrintedSDAsPopulation:floorRange(poss.filter(v=>inside(v.s0,sWin)).map(v=>v.k)),
  countRangeWithPrintedSDLabeledValueAsSE:floorRange(poss.filter(v=>inside(v.se,sWin)).map(v=>v.k))
 };
}
const f=w.table3SingleItemDomain,total=binary(f.overall),gps=binary(f.gps),nurse=binary(f.communityNurses);
const subgroupPossibleCombinedCounts=[gps.meanCountRange[0]+nurse.meanCountRange[0],gps.meanCountRange[1]+nurse.meanCountRange[1]];
function simpson(f,a,b,count=8192){
 const h=(b-a)/count;let s=f(a)+f(b);
 for(let j=1;j<count;j++)s+=(j%2?4:2)*f(a+j*h);
 return s*h/3;
}
function twoTail(n,r){
 const densityKernel=x=>Math.pow((1-x)*(1+x),(n-4)/2);
 return simpson(densityKernel,Math.abs(r),1)/simpson(densityKernel,0,1);
}
const n=w.wholeCohortN,p=w.correlations.attitudeCareApproach,r0=Number(p.r),rHi=interval(p.r)[1],pp=Number(p.pUpperStrict);
let minN=n;
while(twoTail(minN,rHi)>=pp)minN++;
const witness=w.correlations.knowledgeCareApproach;
const rGood=Number(witness.r)+0.00004,tGood=twoTail(n,rGood);
console.log(JSON.stringify({
 singleItemDomain:{total,gps,communityNurses:nurse,subgroupPossibleCombinedCounts,groupMinimumMinusFullMeanMaximum:subgroupPossibleCombinedCounts[0]-total.meanCountRange[1],
  groupMinimumMinusFullMeanAndSampleSdMaximum:subgroupPossibleCombinedCounts[0]-total.countRangeWithPrintedSDAsSample[1]},
 correlation:{
  sampleUpper:n,pointR:r0,upperRoundedR:rHi,tAtUpper:rHi*Math.sqrt((n-2)/(1-rHi*rHi)),
  pointOrdinaryTwoTailAtN390:twoTail(n,r0),lowestOrdinaryTwoTailWithRoundedRAndNAtMost390:twoTail(n,rHi),
  minimumNToYieldPrintedThresholdAtRoundingUpper:minN, pAtNImmediatelyBeforeThreshold:twoTail(minN-1,rHi),
  control:{n,r:rGood,p:tGood,rRoundingMatches:inside(rGood,interval(witness.r)),pRoundingMatches:inside(tGood,interval(witness.p))}
 }
},null,2));
