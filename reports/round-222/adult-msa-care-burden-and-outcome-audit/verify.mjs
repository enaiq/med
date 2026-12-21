// Offline comparison of published cohort aggregates. Node 18+: node verify.mjs
const cells=[
 ["baseline","median","9.6"],["baseline","q1","5.8"],["baseline","q3","17.3"],
 ["month12","median","13.5"],["month12","q1","5.8"],["month12","q3","29.8"],
 ["change MSA-C","median","5.8"],["change MSA-C","q1","-1.0"],["change MSA-C","q3","15.4"],
 ["change MSA-P","median","1"],["change MSA-P","q1","-6.7"],["change MSA-P","q3","8.7"]
];
function fitsGrid(printed,den){
 const digits=printed.includes(".")?printed.split(".")[1].length:0;
 const f=10**digits;
 const p=Number(printed.replace(".",""));
 const nums=[];
 for(let k=-den;k<=den;k++)
   if(Math.abs(2*(100*k*f-p*den))<=den) nums.push(k);
 return nums; // both half-way ties are retained
}
const transformed=cells.map(([visit,stat,value])=>{
 const nums=fitsGrid(value,104);
 return {visit,stat,value,rawNumeratorCandidates:nums,hundredScaleCandidates:nums.map(k=>100*k/104)};
});
const allFits=Array.from({length:208},(_,i)=>i+1).filter(d=>cells.every(x=>fitsGrid(x[2],d).length));
const threshold=62;
const q3=[17.3,29.8];
const hypotheticalRaw62ToHundred=100*threshold/104;
const t={
 print:"Above threshold in discussion",publishedThreshold:threshold,
 sameNumberScaleGapFromQ3:q3.map(x=>threshold-x),
 hypotheticalRaw62ToHundred,linearCandidateGapFromQ3:q3.map(x=>hypotheticalRaw62ToHundred-x),
 combinationsTestedFor104:cells.length,gridCellsCompatible104:transformed.filter(x=>x.rawNumeratorCandidates.length).length,
 candidateDenominatorsUpTo208:allFits,transformed,screened:90,enrolled:89,fas:81,
 subtypeBaselinePct:[46,43].map(x=>100*x/89),fasPct:8100/89
};
const n=[95,57,38,18,29,25,23];
const deaths=[31,21,10,3,2,13,13];
const bed=[21,13,8,1,9,7,4];
const printedBedPct=["32.81","36.11","28.57","6.67","33.33","58.33","40.00"];
const printedDeathPct=["32.63","36.84","26.32","16.67","6.90","52.0","56.52"];
const xw={
 ageOddsCIPrinted:[.828,.998],distanceOfPrintedUpperFromNull:1-.998,minimumGapAllowingThreeDecimalNearestRounding:1-(.998+.0005),
 strata:["overall","MSA-P","MSA-C","CSD","SMD","RAD","MD"].map((group,i)=>{
   let denominator=n[i]-deaths[i];
   const deathRounded=(100*deaths[i]/n[i]).toFixed(printedDeathPct[i].split(".")[1].length);
   const bedRounded=(100*bed[i]/denominator).toFixed(2);
   return {group,nFollowed:n[i],deaths:deaths[i],deathRounded,deathMatch:deathRounded===printedDeathPct[i],bedbound:bed[i],denominatorCandidate:denominator,bedRounded,bedMatch:bedRounded===printedBedPct[i]};
 })
};
if(t.gridCellsCompatible104!==12||allFits.join(",")!=="104,208"||!xw.strata.every(x=>x.deathMatch&&x.bedMatch))throw Error("aggregate check failed");
console.log(JSON.stringify({talisman:t,xuanwu:xw},null,2));
