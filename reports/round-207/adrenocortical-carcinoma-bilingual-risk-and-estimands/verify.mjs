// Published aggregate inputs only; independent Wald and Kaplan–Meier grid checks.
const z975=1.959963984540054;
function erfc(x) {
  let term=x,sum=x;
  for(let i=1;i<=95;i++){term*=-x*x/i;sum+=term/(2*i+1);}
  return 1-2*sum/Math.sqrt(Math.PI);
}
function wald({hr,lo,hi,pPrinted,places}){
  const z975Twice=2*z975;
  const logHR=Math.log(hr);
  const se=Math.log(hi/lo)/z975Twice;
  const p=erfc(Math.abs(logHR/se)/Math.sqrt(2));
  // Keep the printed HR and upper limit at their centers, infer a valid lower-limit candidate.
  const lowerFromPointAndUpper=hr*hr/hi;
  const witnessSE=Math.log(hi/hr)/z975;
  const witnessP=erfc(Math.abs(logHR/witnessSE)/Math.sqrt(2));
  const displayUnit=10**(-places);
  return {hr,lo,hi,pPrinted,se,p,pNearestThree:Number(p.toFixed(3)),
    geometricCenter:Math.sqrt(lo*hi),lowerFromPointAndUpper,witnessP,
    forcedLowerFitsPrint:lowerFromPointAndUpper>=lo-displayUnit/2&&lowerFromPointAndUpper<lo+displayUnit/2};
}
const guangzhou=[
  {field:"cortisol hypersecretion",estimand:"overall survival",hr:14.53,lo:1.11,hi:190.80,pPrinted:0.042,places:2},
  {field:"hypokalemia",estimand:"overall survival",hr:23.60,lo:2.49,hi:223.79,pPrinted:0.006,places:2},
  {field:"hypokalemia",estimand:"recurrence on the reporting subset",hr:6.45,lo:1.41,hi:29.54,pPrinted:0.016,places:2}
];
const englishAbstractOS=[
  {field:"cortisol hypersecretion",hr:23.60,lo:2.49,hi:223.79,pPrinted:0.006},
  {field:"hypokalemia",hr:23.60,lo:2.49,hi:223.79,pPrinted:0.006}
];
const fields=["hr","lo","hi","pPrinted"];
const exactMatchCount=(a,b)=>fields.filter(k=>a[k]===b[k]).length;
const g=guangzhou.map(wald);
const huaxi=wald({hr:7.405,lo:2.561,hi:21.410,pPrinted:"<0.001",places:3});
// At one endpoint, tie blocks telescope into strictly decreasing risk set sizes.
// Only aggregate possible total death counts are returned, not synthetic time or subject rows.
const n=20;
const oneYearPrinted=70.0;
const lowNum=1399n, highNum=1401n, rateDen=2000n;
const maxEvents=(BigInt(n)*(rateDen-lowNum))/rateDen;
const fits=new Set();
function visit(previousRisk,count,numerator,denominator){
  if(numerator*rateDen<lowNum*denominator||BigInt(count)>maxEvents) return;
  if(numerator*rateDen<highNum*denominator) fits.add(count);
  for(let risk=previousRisk-1;risk>=1;risk--){
    visit(risk,count+1,numerator*BigInt(risk-1),denominator*BigInt(risk));
  }
}
visit(n+1,0,1n,1n);
const matchingCountValues=[...fits].sort((a,b)=>a-b);
if(!g.every((r,i)=>r.pNearestThree===guangzhou[i].pPrinted&&r.forcedLowerFitsPrint&&Number(r.witnessP.toFixed(3))===guangzhou[i].pPrinted)||
  matchingCountValues.join(",")!=="2,3,4,5,6" ||
  !huaxi.forcedLowerFitsPrint || !(huaxi.p<0.001)) throw Error("reproduction failure");
console.log(JSON.stringify({
 guangzhou:{osN:20,recurrenceSubsetN:18,englishAbstractOS,reportedTriplesAndWald:g,
 exactMatches:{englishTwoOS:exactMatchCount(...englishAbstractOS),
  englishFirstVsChineseSecond:exactMatchCount(englishAbstractOS[0],guangzhou[1]),
  englishFirstVsChineseFirst:exactMatchCount(englishAbstractOS[0],guangzhou[0])},
 englishFirstVsChineseFirstHRRatio:englishAbstractOS[0].hr/guangzhou[0].hr,
 englishFirstVsChineseFirstHRDifference:englishAbstractOS[0].hr-guangzhou[0].hr},
 oneYearKaplanMeierGrid:{initialN:n,oneYearPrinted,roundingRateInterval:[0.6995,0.7005],
  eventBudgetUpperBound:Number(maxEvents),matchingCountValues},
 huaxiAdultIndependentStageOS:huaxi
},null,2));
