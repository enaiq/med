"use strict";
// Only group values from the cited publications. Run: node verify.mjs.
const nPersons=183, nEyes=246, unilateral=120, bilateral=63;
const onsetByEye=[33,123,90];
const field=[90,63,32,22,11,15,13];
// Table 2 order: diffuse, ring, wedge, superior, inferior, arcuate, quadrant.
const table2Under60=[66,23,9,3,47,15,6];
const table2AtLeast60=[24,9,6,10,16,7,5];
const table2Totals=[90,32,15,13,63,22,11];
const publishedFieldPercent=[36.6,25.6,13.0,8.9,4.5,6.1,5.3];
const sum=a=>a.reduce((x,y)=>x+y,0);
const q=(x,d=12)=>Number(x.toFixed(d));
const percentage=(x,n)=>q(100*x/n);
function grid(n,print,digits){
 const scale=10**digits,p=Math.round(print*scale), out=[];
 for(let i=0;i<=n;i++){
  if(200*scale*i>=(2*p-1)*n&&200*scale*i<(2*p+1)*n)out.push(i);
 }
 return out;
}
if(unilateral+bilateral!==nPersons||unilateral+2*bilateral!==nEyes
 ||sum(field)!==nEyes||sum(onsetByEye)!==nEyes||
 table2Totals.some((n,i)=>table2Under60[i]+table2AtLeast60[i]!==n))throw Error("group accounting");
const atLeast45=onsetByEye[1]+onsetByEye[2];
const personGrid=grid(nPersons,86.6,1), eyeGrid=grid(nEyes,86.6,1);
const firstObservedAtLeast45=[nPersons-onsetByEye[0],nPersons-Math.ceil(onsetByEye[0]/2)];
if(personGrid.length||String(eyeGrid)!==String(atLeast45))throw Error("age unit");
const fieldRows=field.map((x,i)=>({eyes:x,publishedPercent:publishedFieldPercent[i],calcPercent:percentage(x,nEyes)}));
if(fieldRows.some(x=>x.calcPercent.toFixed(1)!==x.publishedPercent.toFixed(1)))throw Error("eye-control rows");
const ageTable2Totals=[sum(table2Under60),sum(table2AtLeast60)];
console.log(JSON.stringify({
 ijoAdult:{ageAtPresentationRange:[29,81],nPersons,nEyes,unilateral,bilateral,onsetByEye,
  publishedPercentAtLeast45:86.6,personGrid,eyeGrid,
  closestCountsOn183:[158,159].map(i=>[i,percentage(i,nPersons)]),
  percentAtLeast45ForEyes:percentage(atLeast45,nEyes),
  eligiblePersonsAtFirstRecordedEyeEventRange:firstObservedAtLeast45,
  eligiblePersonsPercentRange:firstObservedAtLeast45.map(i=>percentage(i,nPersons)),
  table2Under60,table2AtLeast60,
  onsetUnder60AndAtLeast60:[onsetByEye[0]+onsetByEye[1],onsetByEye[2]],
  ageTable2Totals,atLeast60Difference:ageTable2Totals[1]-onsetByEye[2],
  diffuse:{eyes:90,counts:[66,24],readPublishedPercent:[61.8,28.2],calcPercent:[percentage(66,90),percentage(24,90)]},
  fieldRows},
 zhongshanPaperOnly:{
  hypertension:{printedNumerator:41,printedDenominator:133,printedPercent:36.3,printedFractionPercent:percentage(41,133),reportedCohortFractionPercent:percentage(41,113)},
  hyperlipidemia:{printedNumerator:82,printedDenominator:113,printedPercent:82,printedFractionPercent:percentage(82,113)},
  comparator:{liThreeYearFellowEyePercent:29.2,quotedHayrehPercent:6.4,hayrehPeople:594,hayrehEyes:829,ipsilateralEyes:53,medianFollowUpYears:3.1,ipsilateralFractionPercent:percentage(53,829)}
 }
},null,2));
