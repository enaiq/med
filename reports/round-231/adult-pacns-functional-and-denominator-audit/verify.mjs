// Published clinical group margins from Wang et al., Tables 1–3. No individual records.
const small=29,large=18,all=small+large,study=[
 ["table1","female sex",10,29,10,18,".155"],
 ["table1","underlying conditions",9,29,6,18,".869"],
 ["table1","headache",11,29,5,18,".475"],
 ["table1","dizziness",4,29,3,18,"1.000"],
 ["table1","focal neurological deficit",17,29,16,18,".027"],
 ["table1","limb weakness/sensory",10,29,15,18,".001"],
 ["table1","aphasia",5,29,6,18,".291"],
 ["table1","visual symptoms",5,29,1,18,".384"],
 ["table1","ataxia",1,29,1,18,"1.000"],
 ["table1","encephalopathy",16,29,5,18,".066"],
 ["table1","seizures",10,29,2,18,".095"],
 ["table1","cognitive dysfunction",9,29,2,18,".164"],
 ["table1","neuropsychiatric manifestations",1,29,1,18,"1.000"],
 ["table1","fever",4,29,2,18,"1.000"],
 ["table1","spinal-cord symptoms",1,29,0,18,"1.000"],
 ["table2","baseline mRS <=2",9,29,11,18,".043"],
 ["table2","year-1 mRS <=2",21,29,10,18,".236"],
 ["table2","year-2 mRS <=2",16,19,7,12,".206"],
 ["table3","year-1 improvement",20,29,10,18,".352"],
 ["table3","year-1 no improvement",5,29,3,18,"1.000"],
 ["table3","year-1 relapse/worsening/death",4,29,5,18,".274"]
];
function choose(n,k) {
  if(k<0||k>n)return 0n;
  let B=1n;
  for(let j=1;j<=Math.min(k,n-k);j++)B=B*BigInt(n+1-j)/BigInt(j);
  return B;
}
function fisher(a,n,c,m){
  const positives=a+c, N=n+m, q=x=>choose(positives,x)*choose(N-positives,n-x),
        cut=q(a), den=choose(N,n);
  let summed=0n;
  for(let x=Math.max(0,n-(N-positives));x<=Math.min(positives,n);x++){
    const w=q(x);
    if(w<=cut)summed+=w;
  }
  return Number(summed)/Number(den);
}
function normalTwo(z){
  let intervals=8192,h=z/intervals;
  const density=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
  let res=density(0)+density(z);
  for(let i=1;i<intervals;i++)res+=(i%2?4:2)*density(h*i);
  return 1-2*res*h/3;
}
function compare([table,field,a,n,c,m,printed]){
  const b=n-a,d=m-c,N=n+m,g=a+c,k=b+d;
  const expectedMin=Math.min(n,m)*Math.min(g,k)/N;
  const chisq=N*(a*d-b*c)**2/(n*m*g*k);
  const p=normalTwo(Math.sqrt(chisq));
  const pFisher=fisher(a,n,c,m);
  const chisqYates=N*Math.max(0,Math.abs(a*d-b*c)-N/2)**2/(n*m*g*k);
  const pick=expectedMin>=5?p:pFisher;
  const reported=Number(printed).toFixed(3);
  return {table,field,positivesAndTotals:[[a,n],[c,m]],minimumExpected:expectedMin,
    pPearson:p,pYates:normalTwo(Math.sqrt(chisqYates)),pFisher,
    matchesHybridRule:pick.toFixed(3)===reported,reported,
    hybridMethod:expectedMin>=5?"Pearson":"Fisher"};
}
function intFractions(printed,maxDen,num=null){
  const options=[];
  for(let n=1;n<=maxDen;n++)for(let k=0;k<=n;k++){
    if((num===null||num===k)&&(2*printed-1)*n<=2000*k&&2000*k<(2*printed+1)*n)options.push([k,n]);
  }
  return options;
}
const checks=study.map(compare);
const hits=Object.fromEntries(["table1","table2","table3"].map(t=>[
  t,[checks.filter(c=>c.table===t&&c.matchesHybridRule).length,checks.filter(c=>c.table===t).length]
]));
const twoYearsAvail={small:[16,19,29],large:[7,12,18]};
const bounds=([yes,observed,total])=>[yes/total,(yes+total-observed)/total];
const [pLo,pHi]=bounds(twoYearsAvail.small),[qLo,qHi]=bounds(twoYearsAvail.large);
const out={
  localDeficit:{printedSmallFraction:[17,small],printedSmallPercent:58.2,
    recomputedSmallPercent:100*17/small,printedLargeFraction:[16,large],recomputedLargePercent:100*16/large,
    hypotheticalDenominatorIntervalWithNumerator17:[1700/58.25,1700/58.15],
    allFractionsDenominatorAtMost47:intFractions(582,all),
    firstIntegerCandidateOverAllDenominators:intFractions(582,80)[0]},
  reportedAgeOnset:{small:48,large:42.5,resultsP:.347,table1P:.319},
  univariate:{referenceThreshold:.05,ageP:.076,seizuresP:.061},
  functionalSelection:{baselineAndOneYear:[29,18],twoYearObserved:[19,12],
    year2ObservedProportion:[16/19,7/12],
    year2ObserveOnlyDifference:16/19-7/12,
    hypotheticalAllEnrolleeBounds:{small:[pLo,pHi],large:[qLo,qHi],difference:[pLo-qHi,pHi-qLo]}},
  groupComparisons:{method:"Pearson if minimum expected cell >=5, otherwise probability-order two-sided Fisher exact; candidate rule, not identified implementation",hits,checks}
};
if(out.localDeficit.allFractionsDenominatorAtMost47.length!==0
 || JSON.stringify(out.localDeficit.firstIntegerCandidateOverAllDenominators)!=="[32,55]"
 || checks.some(c=>!c.matchesHybridRule))throw Error("reproduction check failed");
console.log(JSON.stringify(out,null,2));
