// Aggregate-only, offline reproduction. Run node verify.mjs.
const dec=(a,d=8)=>Number(a.toFixed(d));
const sum=(a)=>a.reduce((i,j)=>i+j,0);
const percent=(a,n)=>100*a/n;
// Target p is one decimal expressed in tenths of a percentage point.
// Include both rounding endpoints so the set is conservative.
const within=(a,n,p)=>Math.abs(2000*a-2*p*n)<=n;
const denom=(a,p,max)=>Array.from({length:max-a+1},(_,i)=>a+i).filter(n=>within(a,n,p));
const nOld=52, hcc=[3,115], registry=211, incident=170;
const rows = [
 ['hepatic involvement',74,787,44,846],
 ['cirrhosis',18,191,13,250],
 ['cirrhotic complications',9,96,6,115],
 ['neurological involvement',16,170,5,96],
 ['psychiatric involvement',12,128,6,115],
 ['death',9,96,13,250]
];
const controls=rows.map(([label,a,p,b,q])=>({label,
  adult20_to_39:{count:a,n:94,printedPercent:p/10,exactPercent:dec(percent(a,94)),matches:within(a,94,p)},
  adult40_plus:{count:b,n:52,printedPercent:q/10,exactPercent:dec(percent(b,52)),matches:within(b,52,q)}}));
const discussion=[
 ['20–39',73,445,94,[20,15,19,19]],
 ['≥40',39,246,52,[19,9,11]]
].map(([age,count,p,nClinical,incidentTable])=>({age,discussionCount:count,
  discussionPercent:p/10,incidentTable,incidentSum:sum(incidentTable),clinicalTableN:nClinical,
  registryClinicalPercent:dec(percent(nClinical,registry)),incidentCohortPercent:dec(percent(count,incident)),
  candidateDenominatorsForPrintedPair:denom(count,p,registry)}));
const pooled=(a,b,m,f)=>(a+b)/(a/m+b/f);
const rateRows=[
  ['20–24',10,10,20,2.64,2.52,2.58],
  ['35–39',9,10,19,1.92,1.70,1.80],
  ['40–44',10,9,19,1.92,1.54,1.74]
].map(([age,a,b,t,m,f,r])=>{
  const s=.005,lo=pooled(a,b,m-s,f-s),hi=pooled(a,b,m+s,f+s),rlo=r-s,rhi=r+s;
  return {age,counts:[a,b,t],rates:[m,f,r],pooledCenter:dec(pooled(a,b,m,f)),
    pooledWindow:[dec(lo),dec(hi)],printedTotalWindow:[dec(rlo),dec(rhi)],
    minimumGap:dec(Math.max(0,rlo-hi,lo-rhi))};
});
const verified = {
 registry,incident,
 hccOlder:{n:nOld,printedCount:hcc[0],printedPercent:hcc[1]/10,ratioPercent:dec(percent(hcc[0],nOld)),
  countsForPrintedPercent:Array.from({length:nOld+1},(_,i)=>i).filter(k=>within(k,nOld,hcc[1])),
  denominatorsForPrintedCountAndPercent:denom(hcc[0],hcc[1],registry)},
 adultTable4Controls:controls,
 discussion, pooledRateConditions:rateRows
};
if (!controls.every(r=>r.adult20_to_39.matches&&r.adult40_plus.matches) ||
    !discussion.every(r=>r.discussionCount===r.incidentSum) ||
    JSON.stringify(verified.hccOlder.countsForPrintedPercent)!=='[6]' ||
    JSON.stringify(discussion.map(x=>x.candidateDenominatorsForPrintedPair))!=='[[164],[]]' ||
    JSON.stringify(rateRows.map(x=>x.minimumGap>0))!=='[false,false,true]') throw Error('aggregate cross-check');
console.log(JSON.stringify(verified,null,2));
