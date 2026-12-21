'use strict';
const fs=require('node:fs'),path=require('node:path');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const assert=(ok,s)=>{if(!ok)throw Error(s)};
const a=d.taiyuan,b=d.beijing,c=d.taichung;
const sum=x=>x.reduce((v,z)=>v+z,0);
const equalRound=(a,b,n)=>Number(a.toFixed(n))===b;
const passes=a.cfa.map(z=>({label:z.label,atOwnIdeal:z.direction==='lt'?z.value<z.cutoff:z.value>z.cutoff,
 statedCutoffMinusModel:Number((z.cutoff-z.value).toFixed(3))}));
const efaContributionSumPct=Number(sum(a.efaContributionPct).toFixed(3));
function poss(k,n,t){
 return 2000*k>=(2*t-1)*n&&2000*k<(2*t+1)*n;
}
function hasR(n,t){for(let k=0;k<=n;k++)if(poss(k,n,t))return true;return false;}
const beijingPossibleReferencePositiveCounts=[];
for(let p=1;p<b.n;p++)if(hasR(p,b.reported.sensitivityThousandths)&&hasR(b.n-p,b.reported.specificityThousandths))beijingPossibleReferencePositiveCounts.push(p);
const bounds=(v,x)=>v>=x[0]&&v<=x[1];
const methodBand=x=>x<c.methods.robustStrictlyBelow?'robust':bounds(x,c.methods.prefrailBounds)?'prefrail':x>c.methods.frailStrictlyAbove?'frail':null;
const tableBand=x=>x<=c.table1.robustAtMost?'robust':bounds(x,c.table1.prefrailBounds)?'prefrail':x>=c.table1.frailAtLeast?'frail':null;
const range=Array.from({length:c.versionItems+1},(_,k)=>k);
const grouping={
 differentiatingIntegerScores:range.filter(x=>methodBand(x)!==tableBand(x)),
 countsMatch:sum(c.table1.groupCounts)===c.n,
 printedPctMatch:c.table1.groupCounts.map((n,i)=>equalRound(100*n/c.n,c.table1.printedPct[i],c.table1.percentDec[i]))
};
function walkCI(z){return {ordered:z.ci[0]<=z.ci[1],containsPointInSortedEndpoints:z.or>=Math.min(...z.ci)&&z.or<=Math.max(...z.ci)}}
const k=3.919927969080108; // two times the 0.975 standard-normal quantile
function normTwoSided(z){
  const high=12,n=4000,h=(high-z)/n;
  const f=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
  let q=f(z)+f(high);
  for(let i=1;i<n;i++)q+=(i%2?4:2)*f(z+i*h);
  return 2*q*h/3;
}
function p(or,lo,hi){return normTwoSided(k*Math.abs(Math.log(or))/Math.log(hi/lo));}
const wad=c.table2.adjusted2;
const lo=wad.ci[0],hi=wad.ci[1],t=.5*10**(-wad.numberOfDecimals);
const limits=[p(wad.or-t,lo+t,hi-t),p(wad.or+t,lo-t,hi+t)];
const wc=c.table2.adjusted2Walking;
const positiveP=p(wc.or,...wc.ci);
assert(efaContributionSumPct===a.printedCumulativePct&&passes.filter(z=>!z.atOwnIdeal).map(z=>z.label).join(',')==='NFI,TLI','CFA context');
assert(beijingPossibleReferencePositiveCounts.length===6,'abstract compatibility control');
assert(grouping.differentiatingIntegerScores.join(',')==='3'&&grouping.countsMatch&&grouping.printedPctMatch.every(Boolean),'group label');
assert(!walkCI(c.table2.crudeWalkingText).ordered&&walkCI(c.table2.crudeWalkingTable).containsPointInSortedEndpoints,'crude interval');
assert(limits[1]<wad.p-t&&equalRound(positiveP,wc.p,wc.numberOfDecimals),'conditional Wald');
console.log(JSON.stringify({
 taiyuan:{efaContributionSumPct,passes},
 beijing:{n:b.n,beijingPossibleReferencePositiveCounts},
 taichung:{grouping,crudeText:walkCI(c.table2.crudeWalkingText),crudeTable:walkCI(c.table2.crudeWalkingTable),
 conditionalLogWald:{fromCenterPrintedFields:p(wad.or,...wad.ci),printedP:wad.p,conservativeWindowFromPrintedFields:limits,otherRowPositiveControlP:positiveP,otherRowPrintedP:wc.p}}
},null,2));
