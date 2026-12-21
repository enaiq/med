// Offline check of clinical aggregate publication fields only. Run node verify.mjs.
const rnd=(v,d=9)=>Number(v.toFixed(d));
const pct=(k,n)=>100*k/n;
// One decimal percentages, symmetric closed rounding window.
const matches=(k,n,pt)=>Math.abs(2000*k-2*n*pt)<=n;
const compatiblePairs=(pt,max)=>{
  const out=[];
  for(let n=1;n<=max;n++) for(let k=0;k<=n;k++) if(matches(k,n,pt)) out.push([k,n]);
  return out;
};
const n=38, screened=46, reportedCount=10, reportedPctTenths=283;
const noDen=Array.from({length:screened-reportedCount+1},(_,i)=>i+reportedCount).filter(d=>matches(reportedCount,d,reportedPctTenths));
const phenotype=[
 ['myelitis',9,237],['encephalomyelitis',11,289],['encephalitis',7,184],['meningoencephalomyelitis',7,184],['meningitis/spinal meningitis',3,79],['peripheral neuropathy',1,26]
];
const manifestations=[['motor',22,579],['sensory',24,632]];
const ck=([label,k,p])=>({label,eventCount:k,publishedPercent:p/10,computedPercent:rnd(pct(k,n)),closedRoundMatches:matches(k,n,p)});
const relapse=[[3,1,38,26],[6,5,38,132],[12,9,36,250],[24,11,26,423]].map(([month,k,d,p])=>({month,count:k,n:d,printedPercent:p/10,rawPercent:rnd(pct(k,d)),compatible:matches(k,d,p)}));
// Lanczos log-gamma; df takes small positive integer values.
const lanczos=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-0.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
function lg(z){z-=1;let s=.99999999999980993;for(let i=0;i<lanczos.length;i++)s+=lanczos[i]/(z+i+1);const t=z+7.5;return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(s);}
function tApprox(r,n){
  const df=n-2,t=r*Math.sqrt(df/(1-r*r)),c=Math.exp(lg((df+1)/2)-lg(df/2))/Math.sqrt(df*Math.PI);
  const f=x=>c*Math.pow(1+x*x/df,-(df+1)/2);
  const h=t/256;let y=f(0)+f(t);
  for(let i=1;i<256;i++)y+=(i%2===0?2:4)*f(i*h);
  return {t,p:1-2*y*h/3};
}
const rUpper=.0355;
const pp=Array.from({length:n-2},(_,i)=>i+3).map(n=>({n,...tApprox(rUpper,n)})).sort((a,b)=>a.p-b.p);
const zheng={nAdultLate:30,headacheTableCount:11,headacheTextPctTenths:110,headacheTablePctTenths:366,
 observedRelapseAtYear:7, observedRelapseAtEnd:9, pooledNAtEnd:11, lateTimeMedian:12.8,lateTimeMin:2,lateTimeMax:34,proseOverallMean:7};
const loMed=zheng.lateTimeMedian-.05, loMin=zheng.lateTimeMin-.5, loMax=zheng.lateTimeMax-.5;
const loSum=4*loMin+4*loMed+loMax;
const perf={
 wu2025:{screened,n,ageRange:[19,75],table1Autonomic:{reportedCount,printedPercent:reportedPctTenths/10,
   fullNPercent:rnd(pct(reportedCount,n)),compatibleDenomsForPrintedCount:noDen,
   allPairsInScreenedCapForPrintedPercent:compatiblePairs(reportedPctTenths,screened)},
   phenotypeCountSum:phenotype.reduce((v,r)=>v+r[1],0),phenotypeChecks:phenotype.map(ck),nearbySymptomChecks:manifestations.map(ck),
   printedOneYearAgeResult:{label:'CI',oneValue:-.035,p:.037},
   ifLabelIsRhoUsualTwoSidedT:{rUpper,nAtMin:pp[0].n,tAtMin:rnd(pp[0].t),pMinimum:rnd(pp[0].p),pAtN36:rnd(tApprox(rUpper,36).p)},relapse},
 yu2026:{published:zheng,headacheFractionPct:rnd(pct(zheng.headacheTableCount,zheng.nAdultLate)),
   matchingCountsForProse:Array.from({length:zheng.nAdultLate+1},(_,i)=>i).filter(k=>matches(k,zheng.nAdultLate,zheng.headacheTextPctTenths)),
   truncationPct:Math.floor(pct(zheng.headacheTableCount,zheng.nAdultLate)*10)/10,
   adultRelapsePct:[rnd(pct(zheng.observedRelapseAtYear,zheng.nAdultLate)),rnd(pct(zheng.observedRelapseAtEnd,zheng.nAdultLate))],
   boundIfCommonFirstRelapseTimes:{lowerSumFromLateAdultGroup:rnd(loSum),minimumPooledMean:rnd(loSum/zheng.pooledNAtEnd),upperPrintedMean:zheng.proseOverallMean+.5}}
};
if (JSON.stringify(perf.wu2025.table1Autonomic.allPairsInScreenedCapForPrintedPercent)!=='[[13,46]]' ||
    noDen.length || perf.wu2025.phenotypeCountSum!==n || ![...phenotype,...manifestations].every(r=>ck(r).closedRoundMatches) ||
    !relapse.every(r=>r.compatible) || pp[0].n!==n || pp[0].p<.8324 ||
    perf.yu2026.matchingCountsForProse.length || loSum/zheng.pooledNAtEnd<=zheng.proseOverallMean+.5) throw Error('aggregate checks');
console.log(JSON.stringify(perf,null,2));
