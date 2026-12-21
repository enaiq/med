"use strict";
// Public group values only. Run: node verify.mjs
const na=35, nb=38, n=na+nb, weight=na*nb/n;
const q=(x,d=12)=>Number(x.toFixed(d));
const weighted=(a,b)=>(na*a+nb*b)/n;
const pooledSd=(s1,s2,d)=>Math.sqrt(((na-1)*s1*s1+(nb-1)*s2*s2+weight*d*d)/(n-1));
const age={
  printedTotal:[54.2,6.5],
  printedGroups:[[55.5,6.9],[52.7,6.3]],
  totalPrintedMeanWindow:[54.15,54.25],
  totalPrintedSdWindow:[6.45,6.55],
  pooledCenter:[q(weighted(55.5,52.7)),q(pooledSd(6.9,6.3,2.8))],
  groupImpliedMeanWindow:[q(weighted(55.45,52.65)),q(weighted(55.55,52.75))],
  groupImpliedSampleSdWindow:[q(pooledSd(6.85,6.25,2.7)),q(pooledSd(6.95,6.35,2.9))]
};
// Student t two tails for df=71: I_x(35.5, .5) with x=df/(df+t²).
// Begin with I_x(.5,.5), apply the incomplete-beta recurrence 35 times.
function twoSidedT71(t){
  const x=71/(71+t*t);
  let s=2/Math.PI*Math.asin(Math.sqrt(x)), delta=2/Math.PI*Math.sqrt(x*(1-x));
  for(let i=0;i<35;i++){const a=.5+i;s-=delta;delta*=x*(a+.5)/(a+1);}
  return s;
}
const JOA={
  printedOneYearGroupMeansAndSDs:[[14.5,2.5],[14.8,3.1]],
  tableOneYearBetweenGroupT:.452, ordinaryTwoSidedPAtDf71:q(twoSidedT71(.452)),
  printedBaselineBetweenGroupT:.517, ordinaryBaselinePAtDf71:q(twoSidedT71(.517))
};
const hainan=[
  ["术前椎管面积",1.035,2.518,[1.863,2.020]],
  ["颈脊髓面积改变量",1.868,5.513,[1.729,2.105]],
  ["术前JOA评分",2.153,6.924,[8.769,9.690]],
  ["术后JOA评分",1.899,22,[13,13.681]]
].map(([label,b,or,ci])=>({label,b,or,ci,expB:q(Math.exp(b)),ciContainsPrintedOR:ci[0]<=or&&or<=ci[1]}));
if(JOA.ordinaryTwoSidedPAtDf71<=.05||age.groupImpliedMeanWindow[1]>=54.15||age.groupImpliedSampleSdWindow[0]<=6.55||hainan.some(r=>r.ciContainsPrintedOR))throw Error("audit inputs");
const sex={women:[16,17,33],men:[19,21,40]};
if(sex.women[0]+sex.women[1]!==sex.women[2]||sex.men[0]+sex.men[1]!==sex.men[2])throw Error("sex closure");
console.log(JSON.stringify({tianjin:{adultAgeRange:[42,78],groupCounts:[na,nb],age,JOA,sex},hainanPrintedOnly:hainan},null,2));
