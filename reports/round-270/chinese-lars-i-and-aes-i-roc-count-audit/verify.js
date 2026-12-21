"use strict";
const fs=require("node:fs"),{join}=require("node:path");
const a=JSON.parse(fs.readFileSync(join(__dirname,"inputs.json"),"utf8"));
const N=a.main2018.statedInformantsN;
function counts(c,mode){
  // Displayed percent×100 is integer, e.g. 65.38% is 6538.
  const d=Number(c.replace(".","")), out=[];
  for(let n=1;n<=N;n++)for(let k=0;k<=n;k++){
    const q=10000*k-d*n;
    if(mode==="round"?2*Math.abs(q)<=n:(q>=0&&q<n))out.push({n,k});
  }
  return out;
}
function grids(row,mode) {
  const pos=counts(row.printedSensitivityPct,mode), neg=counts(row.printedSpecificityPct,mode), out=[];
  for(const p of pos)for(const m of neg){
    const n=p.n+m.n;if(n>N)continue;
    const classifiedPositive=p.k+m.n-m.k;
    out.push({n,referencePositive:p.n,referenceNegative:m.n,tp:p.k,tn:m.k,classifiedPositive,
      largestIfAllRemainingArePositive:classifiedPositive+N-n});
  }
  return out.sort((a,b)=>a.n-b.n||a.referencePositive-b.referencePositive);
}
const summaries=a.main2018.rows.map(r=>{
  const round=grids(r,"round"), truncate=grids(r,"truncate");
  const mx=Math.max(...round.map(w=>w.n));
  return {tool:r.tool,printedRatesPct:[r.printedSensitivityPct,r.printedSpecificityPct],thresholdLabel:r.printedThresholdLabel,
    separatelyNamedPositive:r.separatelyNamedPositive,
    completeNearestCandidates:round.filter(w=>w.n===N),
    completeTruncationCandidates:truncate.filter(w=>w.n===N),
    allNearestEffectiveNs:[...new Set(round.map(w=>w.n))],
    maxNearestN:mx,maxNearestNCandidates:round.filter(w=>w.n===mx),
    allNearestUnderCap:round,allTruncatedUnderCap:truncate};
});
const results={sampleLabel:N,otherPublishedCounts:{NPIApathy:a.main2018.referenceInstrumentReportedPositiveNPIApathy,adaptationInformants:a.version2018.statedInformants,originalPD:a.original2008.PDGroup},rows:summaries,
  premise:"Same ROC point on unweighted integer counts and each outcome uses the same analyzed people. Enumerate the two rates separately for each scale; no common reference assumed."};
const [L,A]=results.rows;
if(L.completeNearestCandidates.length!==1||L.completeNearestCandidates[0].classifiedPositive!==72||
   A.completeNearestCandidates.length||A.maxNearestN!==180||A.maxNearestNCandidates[0].classifiedPositive!==85||
   A.maxNearestNCandidates[0].largestIfAllRemainingArePositive!==86||L.completeTruncationCandidates.length!==1||
   A.completeTruncationCandidates.length)throw Error("local arithmetic preflight");
console.log(JSON.stringify(results,null,2));
