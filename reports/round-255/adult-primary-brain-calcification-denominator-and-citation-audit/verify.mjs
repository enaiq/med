// Printed aggregates only; no individual records, images, or procedures.
const pct=(k,n)=>Number((100*k/n).toFixed(8));
const display=(k,n,dec)=>Math.floor((2*k*100*10**dec+n)/(2*n));
const matchingNums=(n,p,dec)=>Array.from({length:n+1},(_,k)=>k).filter(k=>display(k,n,dec)===p);
const matchingDens=(k,bound,p,dec)=>Array.from({length:bound-k+1},(_,i)=>i+k).filter(n=>display(k,n,dec)===p);
const adult={total:50,symptomatic:41,motor:32,cognitive:29,brainstemCategoryCount:6};
const adjRows=[48,35,34,32,18,39,24,8,3];
const result={
  utrecht:{printedCounts:adult,motorPctAt41:pct(32,41),motorPctAt50:pct(32,50),possibleNumeratorsAt41For78_8:matchingNums(41,788,1),possibleDenominatorsAt32For78_8:matchingDens(32,41,788,1),cognitivePctAt41:pct(29,41),cognitivePctAt50:pct(29,50),brainstemRowPctAt50:pct(6,50),possibleDenominatorsAt6For17_1:matchingDens(6,50,171,1),otherNamedTable3RowsPctAt50:adjRows.map(k=>pct(k,50))}
};
const cited={allLiteratureRecords:516,clinicallyAffected:349,motorOnly:93,motorWithNonmotor:146,parkinsonismPctInClinicallyAffected:27};
const motor=cited.motorOnly+cited.motorWithNonmotor;
const nPar=matchingNums(cited.clinicallyAffected,27,0);
result.consensusCitation={printedBalckCounts:cited,motorAggregateCount:motor,motorPctOf516:pct(motor,516),motorPctOf349:pct(motor,349),parkinsonismNumeratorCandidatesAt349:nPar,carryingSameCandidatesOver516Pct:nPar.map(n=>pct(n,516)),candidateNumeratorsAt516For11_8:matchingNums(516,118,1)};
if(result.utrecht.possibleNumeratorsAt41For78_8.length!==0||result.utrecht.possibleDenominatorsAt6For17_1.join()!=="35")throw Error("arithmetic");
console.log(JSON.stringify(result,null,2));
