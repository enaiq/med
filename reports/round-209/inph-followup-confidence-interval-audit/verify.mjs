// Standard 97.5% t quantiles for the three published follow-up group sizes.
const t={44:2.016692199227824,31:2.042272456301238,25:2.06389856162802};
const design=[
 {month:12,n:44},{month:24,n:31},{month:36,n:25}
];
// k values are unique ordinary proportions recovered at the indicated pDigits,
// not newly obtained counts or individual records.
const rows=[
 ["mRS",12,44,61.40,1,46.40,76.30],
 ["mRS",24,31,48.39,2,23.10,64.90],
 ["mRS",36,25,44.00,2,23.10,64.90],
 ["iNPHGS",12,44,95.45,2,89.00,101.90],
 ["iNPHGS",24,31,80.65,2,65.90,95.40],
 ["iNPHGS",36,25,76.00,2,58.00,94.00],
 ["MMSE",12,44,52.30,1,36.90,67.60],
 ["MMSE",24,31,35.48,2,17.60,53.30],
 ["MMSE",36,25,16.00,2,0.60,31.40]
].map(([measure,month,n,printedRate,pDigits,ciL,ciU])=>{
 const d=10**pDigits;
 const w=Math.round(printedRate*d);
 const kPossible=Array.from({length:n+1},(_,x)=>x)
  .filter(k=>200*d*k>=(2*w-1)*n && 200*d*k<(2*w+1)*n);
 if(kPossible.length!==1) throw Error("candidate cardinality");
 const k=kPossible[0];
 const p=k/n;
 const tHalfWidth=t[n]*Math.sqrt(p*(1-p)/(n-1));
 const tInterval=[100*(p-tHalfWidth),100*(p+tHalfWidth)];
 const printedCI=[ciL,ciU];
 const endpointMatches=tInterval.map((v,i)=>Number(v.toFixed(1))===printedCI[i]);
 return {measure,month,n,printedRate,pDigits,k,rate:100*p,printedCI,
  observedArithmeticCenter:(ciL+ciU)/2,tInterval,endpointMatches};
});
const matchedIntervals=rows.filter(x=>x.endpointMatches.every(Boolean)).length;
const matchedEndpointCount=rows.reduce((s,x)=>s+x.endpointMatches.filter(Boolean).length,0);
const twoYear=rows[1], threeYear=rows[2];
const duplicate=JSON.stringify(twoYear.printedCI)===JSON.stringify(threeYear.printedCI);
const age={n:44,printedMean:64.73,printedSD:7.12,meanMinimum:64.725,sdMaximum:7.125};
const ageMinSampleSD=age.meanMinimum-age.sdMaximum*(age.n-1)/Math.sqrt(age.n);
const ageMinPopulationSD=age.meanMinimum-age.sdMaximum*Math.sqrt(age.n-1);
if(matchedIntervals!==8||matchedEndpointCount!==16||!duplicate||twoYear.k!==15||threeYear.k!==11||
  ageMinSampleSD<18.53||ageMinPopulationSD<=18||rows[3].tInterval[1]<101.85) throw Error("results changed");
console.log(JSON.stringify({design,assessmentRows:rows,matchedIntervals,matchedEndpointCount,
  duplicateTwoAndThreeYearMRSConfidenceIntervals:duplicate,
  ageWithRounding:{...age,ageMinSampleSD,ageMinPopulationSD}
},null,2));
