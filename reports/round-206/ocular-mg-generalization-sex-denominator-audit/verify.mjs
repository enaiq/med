// Recomputes only the published cohort counts in Zhao et al., Tables 1–2 and Results.
const percent=(p,n)=>100*p/n;
const pct1=(p,n)=>Math.floor((2000*p+n)/(2*n))/10;
function erfc(x) {
  let product=x, erfSum=x;
  for (let k=1;k<=40;k++) {
    product *= -x*x/k;
    erfSum += product/(2*k+1);
  }
  return 1-2*erfSum/Math.sqrt(Math.PI);
}
function pearson2x2(a,b,c,d) {
  const total=a+b+c+d;
  const chiSquare=total*((a*d-b*c)**2)/((a+b)*(c+d)*(a+c)*(b+d));
  return {chiSquare,pTwoSided:erfc(Math.sqrt(chiSquare/2))};
}
const table1={allN:69,allMale:37,allFemale:32,persistMale:18,persistFemale:8,
  generalizedMale:19,generalizedFemale:24,printedP:0.043};
const table2={ocularOnsetN:51,printedMale:31,printedFemale:32,printedMalePercent:53.6,
  printedFemalePercent:46.4,persistMale:18,persistFemale:8,convertedMale:13,convertedFemale:12,printedP:0.208};
const ocularMale=table2.persistMale+table2.convertedMale;
const ocularFemale=table2.persistFemale+table2.convertedFemale;
const countBased={
  total:ocularMale+ocularFemale, male:ocularMale, female:ocularFemale,
  malePercent:percent(ocularMale,table2.ocularOnsetN),femalePercent:percent(ocularFemale,table2.ocularOnsetN)
};
const matchingWholeCohortPercentages={
  total:table1.allN,male:table1.allMale,female:table1.allFemale,
  malePercent1:pct1(table1.allMale,table1.allN),
  femalePercent1:pct1(table1.allFemale,table1.allN)
};
function candidateNumerators(denominator,printedDecimalPercent) {
  const target=Math.round(printedDecimalPercent*10);
  return Array.from({length:denominator+1},(_,i)=>i)
    .filter(i=>2000*i>=denominator*(2*target-1) && 2000*i<denominator*(2*target+1));
}
const same51Candidates={
  male:candidateNumerators(table2.ocularOnsetN,table2.printedMalePercent),
  female:candidateNumerators(table2.ocularOnsetN,table2.printedFemalePercent)
};
const reportedTotal=table2.printedMale+table2.printedFemale;
const countUsingPrintedNPercent={
  maleNumeratorLow:(table2.printedMalePercent-0.05)*table2.ocularOnsetN/100,
  maleNumeratorHigh:(table2.printedMalePercent+0.05)*table2.ocularOnsetN/100,
  femaleNumeratorLow:(table2.printedFemalePercent-0.05)*table2.ocularOnsetN/100,
  femaleNumeratorHigh:(table2.printedFemalePercent+0.05)*table2.ocularOnsetN/100
};
const fourfoldAll=pearson2x2(table1.persistMale,table1.persistFemale,table1.generalizedMale,table1.generalizedFemale);
const fourfoldOcular=pearson2x2(table2.persistMale,table2.persistFemale,table2.convertedMale,table2.convertedFemale);
const malePercentByFinalGroup=[
  pct1(table1.persistMale,table1.persistMale+table1.persistFemale),
  pct1(table1.generalizedMale,table1.generalizedMale+table1.generalizedFemale)
];
const femalePercentByFinalGroup=[
  pct1(table1.persistFemale,table1.persistMale+table1.persistFemale),
  pct1(table1.generalizedFemale,table1.generalizedMale+table1.generalizedFemale)
];
const ocularOnsetN=51, observedConvertedN=25;
const timeline=[{months:6,observedByTime:12},{months:24,observedByTime:18},{months:48,observedByTime:23}]
  .map(({months,observedByTime})=>({months,observedByTime,amongObservedConvertedPct:percent(observedByTime,observedConvertedN),amongAllOcularOnsetsPct:percent(observedByTime,ocularOnsetN)}));
if(countBased.total!==table2.ocularOnsetN ||
  reportedTotal!==63 || same51Candidates.male.length!==0 || same51Candidates.female.length!==0 || matchingWholeCohortPercentages.malePercent1!==table2.printedMalePercent ||
  matchingWholeCohortPercentages.femalePercent1!==table2.printedFemalePercent ||
  Number(fourfoldAll.pTwoSided.toFixed(3))!==table1.printedP ||
  Number(fourfoldOcular.pTwoSided.toFixed(3))!==table2.printedP ||
  timeline[1].amongObservedConvertedPct!==72) throw Error("aggregate checks");
console.log(JSON.stringify({input:{table1,table2},table2Sex:{countBased,reportedTotal,matchingWholeCohortPercentages,countUsingPrintedNPercent,same51Candidates},
  table1Direction:{malePercentByFinalGroup,femalePercentByFinalGroup,pearson:fourfoldAll},
  table2SexComparisonPositiveControl:fourfoldOcular,
  cohortFlow:{enrolled:69,pureOcularAtOnset:ocularOnsetN,pureOcularAtOnsetPercent:percent(ocularOnsetN,69),
  observedConvertedN,ocularOnsetObservedConversionPercent:percent(observedConvertedN,ocularOnsetN),timeline}},null,2));
