// R203: deterministic recheck of public aggregate numbers. No data retrieval.
const oneDay=86400000;
function iso(d){return d.toISOString().slice(0,10);}
function addMonths(s,n){
 const d=new Date(s+"T00:00:00Z");
 // All anniversary anchors in this script exist in the shifted month.
 d.setUTCMonth(d.getUTCMonth()+n);
 return iso(d);
}
function daysBy(s,t){return (Date.parse(t)-Date.parse(s))/oneDay;}
const earlyAug2025="2025-08-01", lateAug2025="2025-08-31", studyClose="2025-08-31";
const anniversaryBounds=[addMonths(earlyAug2025,12),addMonths(lateAug2025,12)];
const inPrint={
 Liao:{received:"2025-10-27",accepted:"2026-01-12",published:"2026-01-22",versionOfRecord:"2026-02-16"},
 Wang:{received:"2025-12-03",accepted:"2026-05-28",published:"2026-06-04",versionOfRecord:"2026-08-10"}
};
function timeline(version) {
 return Object.fromEntries(Object.entries(version).map(([state,date])=>[state,{
  date, daysBeforeEarliestPossibleAugustEntrantAnniversary:daysBy(date,anniversaryBounds[0]),
  lastIndexDateForComplete12MonthsByThisDate:addMonths(date,-12)
 }]));
}
function C(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=Math.min(k,n-k);i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function erfcPositive(x) {
 let a=x,t=x;
 for(let j=1;j<=256;j++){
  t*=-x*x/j;
  const k=t/(2*j+1);
  a+=k;
  if(Math.abs(k)<1e-18)break;
 }
 return 1-2*a/Math.sqrt(Math.PI);
}
const groups=[4,57], n=groups[0]+groups[1];
function percentMatches(total,printed) {
 const k=Math.round(printed*10);
 return Array.from({length:total+1},(_,i)=>i).filter(i=>(
   2*(1000*i-k*total)>=-total && 2*(1000*i-k*total)<total
 ));
}
function tests(groups,counts){
 const [a,b]=counts,[n1,n2]=groups;const M=a+b,N=n1+n2;
 const d=Math.abs(a-n1*M/N),v=n1*n2*M*(N-M)/N**3;
 const hyp=k=>C(n1,k)*C(n2,M-k);
 let p=0n;const h=hyp(a);
 for(let k=Math.max(0,M-n2);k<=Math.min(M,n1);k++)if(hyp(k)<=h)p+=hyp(k);
 return {
  pearsonX2:d*d/v,
  pearsonP:erfcPositive(d/Math.sqrt(2*v)),
  yatesP:erfcPositive(Math.max(0,d-0.5)/Math.sqrt(2*v)),
  fisherTwoSidedProbabilityOrdered:Number(p)/Number(C(N,M))
 };
}
const reported=[
 ["impaired-consciousness",75.0,19.3,0.035],
 ["focal-neurologic-deficit",100.0,24.6,0.006],
 ["inferior-sagittal-sinus-thrombosis",75.0,8.8,0.006],
 ["three-or-more-sinuses",100.0,40.4,0.034],
 ["brain-parenchymal-infarction",100.0,43.9,0.046],
 ["midline-shift",75.0,10.5,0.009]
];
const checks=reported.map(([field,r1,r2,pPrinted])=>{
 const q=percentMatches(groups[0],r1),s=percentMatches(groups[1],r2);
 if(q.length!==1||s.length!==1)throw Error("nonunique publication count");
 const counts=[q[0],s[0]], z=tests(groups,counts);
 return {field, printedPercent:[r1,r2], counts,pPrinted,...z,
  matchesAtThreePlaces:{pearson:+z.pearsonP.toFixed(3)===pPrinted,yates:+z.yatesP.toFixed(3)===pPrinted,fisher:+z.fisherTwoSidedProbabilityOrdered.toFixed(3)===pPrinted}
 };
});
const pA=0.873, pairs=groups[0]*groups[1];
const aucTwiceWins=Array.from({length:2*pairs+1},(_,i)=>i)
 .filter(i=>+(i/(2*pairs)).toFixed(3)===pA);
const z95=1.959963984540054, or=1.212, ci=[1.052,1.396];
const waldSE=Math.log(ci[1]/ci[0])/(2*z95);
const data={
 temporal:{
  statedEnrollmentAndFollowupWindow:["2024-01","2025-08"],
  firstAndLastPossible12MonthAnniversariesForAugust2025Entrants:anniversaryBounds,
  ifFollowUpEndedBy2025AugustLatestOrdinary12MonthIndexDate:addMonths(studyClose,-12),
  publisherDatesFromFormalPages:Object.fromEntries(Object.entries(inPrint).map(([a,x])=>[a,timeline(x)]))
 },
 sharedAggregate:{
  registration:"ChiCTR2400080136", screened:100, exclusions:[35,2,1,1], included:n,
  mrsAtLeastTwoMonth3:20, mrsAtLeastTwoMonth12:4, mrsBelowTwoMonth12:57,
  correspondingPercents:[20/n,4/n,57/n].map(p=>Math.round(1000*p)/10)
 },
 liaoCategorical:{groupSizesPoorFavorable:groups, checks, concordantRows:{
  pearson:checks.filter(x=>x.matchesAtThreePlaces.pearson).length,
  yates:checks.filter(x=>x.matchesAtThreePlaces.yates).length,
  fisher:checks.filter(x=>x.matchesAtThreePlaces.fisher).length
 }},
 controls:{
  printedSensitivitySpecificity:[75.0,93.0],
  thresholdCandidates:{TP:percentMatches(4,75.0),TN:percentMatches(57,93.0)},
  printedAUC:pA, aucTwiceWins, empiricalAucGridValues:aucTwiceWins.map(k=>k/(2*pairs)),
  hosmerLemeshowChiSquare:{value:7.362,testedDF:4,chiSquareUpperTail:Math.exp(-7.362/2)*(1+7.362/2)},
  oddsRatioWald:{or,ci,geoCenter:Math.sqrt(ci[0]*ci[1]),seFromWidth:waldSE,twoSidedP:erfcPositive(Math.abs(Math.log(or))/waldSE/Math.SQRT2)}
 }
};
if(data.liaoCategorical.concordantRows.fisher!==6 || data.liaoCategorical.concordantRows.pearson!==0)throw Error("methods pattern");
if(data.temporal.publisherDatesFromFormalPages.Liao.versionOfRecord.daysBeforeEarliestPossibleAugustEntrantAnniversary!==166)throw Error("date arithmetic");
if(data.controls.thresholdCandidates.TP.join()!=="3" || data.controls.thresholdCandidates.TN.join()!=="53")throw Error("threshold");
console.log(JSON.stringify(data,null,2));
