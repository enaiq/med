// R202: public aggregate inputs; no packages, random draws, or network.
function choose(n,k) {
  if(k<0||k>n)return 0n;
  let z=1n; const h=Math.min(k,n-k);
  for(let i=1;i<=h;i++) z=z*BigInt(n-i+1)/BigInt(i);
  return z;
}
function erfcPositive(x) {
  let s=x, term=x;
  for (let j=1;j<=200;j++) {
    term*=-x*x/j;
    const next=term/(2*j+1);
    s+=next;
    if(Math.abs(next)<1e-18)break;
  }
  return 1-2*s/Math.sqrt(Math.PI);
}
function independent(n1,n2,a,b) {
  const N=n1+n2,M=a+b,e=n1*M/N,v=n1*n2*M*(N-M)/N**3;
  const g=k=>choose(n1,k)*choose(n2,M-k);
  let num=0n; const observed=g(a);
  for(let k=Math.max(0,M-n2);k<=Math.min(n1,M);k++) if(g(k)<=observed)num+=g(k);
  const difference=Math.abs(a-e);
  return {
    aggregate:{groupSizes:[n1,n2],featureCounts:[a,b]},
    pearsonX2:difference**2/v,
    pearsonP:erfcPositive(difference/Math.sqrt(2*v)),
    continuityCorrectedP:erfcPositive(Math.max(0,difference-0.5)/Math.sqrt(2*v)),
    fisherTwoSidedP:Number(num)/Number(choose(N,M))
  };
}
function allExactMcNemar(n,a,b) {
  const ans=[];
  for(let c=Math.max(0,a+b-n);c<=Math.min(a,b);c++) {
    const d1=a-c,d2=b-c,D=d1+d2;
    let num=0n;
    for(let k=0;k<=Math.min(d1,d2);k++)num+=choose(D,k);
    const p=Math.min(1,2*Number(num)/2**D);
    ans.push({sharedPositivePairCountHypothesis:c,discordantCountHypothesis12:d1,discordantCountHypothesis21:d2,twoSidedExactP:p});
  }
  return ans;
}
function agePooling() {
  const n=90,m=19,N=n+m,g1={mean:63.3,sd:11.2},g2={mean:68.8,sd:6.1};
  const pooledMean=(a,b)=>(n*a+m*b)/N;
  const shift=(a,b)=>(n*m/N)*(b-a)**2;
  const ss=(a,b,s,t)=>(n-1)*s*s+(m-1)*t*t+shift(a,b);
  const d=0.05;
  // Minimum includes the case of subgroup sample SD; using subgroup population
  // SD could only increase within-group SS for the same displayed SD.
  const lowerSS=ss(g1.mean+d,g2.mean-d,g1.sd-d,g2.sd-d);
  return {
    n:[n,m], groupAges:[g1,g2], overallPrinted:{mean:64,sd:8},
    overallPrintedSdUpper:8.5,
    weightedMean:pooledMean(g1.mean,g2.mean),
    meanRangeWithRounding:[pooledMean(g1.mean-d,g2.mean-d),pooledMean(g1.mean+d,g2.mean+d)],
    pooledSampleSdCenter:Math.sqrt(ss(g1.mean,g2.mean,g1.sd,g2.sd)/(N-1)),
    pooledSampleSdLower:Math.sqrt(lowerSS/(N-1)),
    pooledSdLowerEitherConvention:Math.sqrt(lowerSS/N)
  };
}
const output={
 xiamenCongress:{
   totalPerGroup:73,
   migrainePrintedP:0.028,historyOfHypertensionPrintedP:0.003,
   migraine:independent(73,73,9,2),
   historyOfHypertension:independent(73,73,29,13),
   migrainePairedHypotheses:allExactMcNemar(73,9,2)
 },
 tempisOriginal:{
   printedP:{migraine:0.020,hypothyroidism:0.009,atrialFibrillation:"<0.001"},
   migraine:independent(90,19,13,0),
   hypothyroidism:independent(90,19,25,0),
   atrialFibrillation:independent(90,19,1,4),
   age:agePooling(),
   recurrenceEndpointCounts:{
     evaluatedCohort:109, recurrentGroup:19, recurrentGroupFraction:19/109,
     withinRecurrentGroupPriorHistory:13, afterIndexDuringFollowUp:6, afterIndexFractionAmongRecurrentGroup:6/19
   }
 },
 domesticJournalControl:{
   total:15,recurrentReported:2, onePersonOneObservationCandidateFemale:10,
   fractionForFemale:10/15, singleDecimalPercent:Math.round(1000*10/15)/10, integerPercent:Math.round(100*10/15)
 }
};
if(output.xiamenCongress.migraine.pearsonP.toFixed(3)!=="0.028") throw Error("conference migraine");
if(output.xiamenCongress.historyOfHypertension.pearsonP.toFixed(3)!=="0.003") throw Error("conference hypertension");
if(output.tempisOriginal.migraine.pearsonP<=0.05 || output.tempisOriginal.hypothyroidism.pearsonP.toFixed(3)!=="0.009" || output.tempisOriginal.atrialFibrillation.pearsonP>=0.001) throw Error("TEMPiS controls");
if(output.tempisOriginal.age.pooledSdLowerEitherConvention<=8.5) throw Error("age bound");
console.log(JSON.stringify(output,null,2));
