// Only aggregate values printed in the cited journals. Run: node verify.mjs
const fix=(x,d=6)=>Number(x.toFixed(d));
const ward=[
 ["dizziness_or_balance",3411,1484,14841,155,1],
 ["unsteady",2094,907,9074,96,1],
 ["dark",691,294,2943,32,1],
 ["uneven_surface",572,238,2880,27,1],
 ["head_movement_visual_blur",301,128,2112,15,1],
 ["drifting",264,113,1990,13,1],
 ["big_problem",79,32,1364,4,1],
 ["one_year",70,27,1319,4,1],
 ["neurologic_exclusion",16,5,947,8,2],
 ["ophthalmic_exclusion",12,3,28,5,2],
];
// Unit: one per 100,000. Printed hundredths of a percent imply ±5 in
// this unit; printed integer counts per 100,000 imply ±0.5. Use doubled
// integers to avoid floating comparisons. CI precision is row-specific.
const rows=ward.map(([field,n,p,r,upper,ciDigits])=>{
  const pctCenter=p*10;
  const ciScale=1000/10**ciDigits;
  const cap=2*upper*ciScale+ciScale;
  return {field,n,printedPercent:p/100,printedPer100k:r,
    pctColumnCenterPer100k:pctCenter,otherColumnAsPercent:r/1000,
    compatibleAtDisplayPrecision:Math.abs(2*r-2*pctCenter)<11,
    aboveUpperCIAtDisplayPrecision:2*r-1>cap,
    minDistanceFromUpperCIInPercentagePoints:fix(Math.max(0,(2*r-1-cap)/2000),4)};
});
const compatible=rows.filter(x=>x.compatibleAtDisplayPrecision).map(x=>x.field);
const incompatible=rows.filter(x=>!x.compatibleAtDisplayPrecision).map(x=>x.field);
if(compatible.length!==4 || incompatible.length!==6 || rows.filter(x=>x.aboveUpperCIAtDisplayPrecision).length!==6) throw Error('Ward unit control');
const daily=[39,8,8,14];
const inPrint=[60,12,12,20];
const nUZA=69, nMUMC=50, nFall=45, nNoFall=71, nUnknown=3;
const sameWholePercent=(k,n,p)=>n*(2*p-1)<=200*k && 200*k<n*(2*p+1);
const possibleDenominators=daily.map((k,i)=>Array.from({length:nUZA},(_,j)=>j+1)
 .filter(n=>n>=k&&sameWholePercent(k,n,inPrint[i])));
const common=possibleDenominators[0].filter(n=>possibleDenominators.every(a=>a.includes(n)));
const actual=daily.map(k=>fix(100*k/nUZA));
const recalculatedWhole=daily.map(k=>Math.round(100*k/nUZA));
if(daily.reduce((a,b)=>a+b)!==69 || recalculatedWhole.join()!==[57,12,12,20].join() || common.length!==0) throw Error('fall denominators');
if(!sameWholePercent(nFall,nFall+nNoFall,39) || sameWholePercent(nFall,nUZA+nMUMC,39)
 || nFall+nNoFall+nUnknown!==nUZA+nMUMC) throw Error('overall positive control');
console.log(JSON.stringify({
 ward:{rows,compatible,incompatible,estimatedPer100kFromRoundedUSBase:fix(64046/225200000*100000),
     crudeTwelvePer100k:fix(12/21782*100000)},
 dobbels:{ageRange:[21,83],nUZA,nMUMC,nFall,nNoFall,nUnknown,counts:daily,
    printedWholePercent:inPrint,printedSum:inPrint.reduce((a,b)=>a+b),recalculatedPercent:actual,
    recalculatedWhole,recalculatedWholeSum:recalculatedWhole.reduce((a,b)=>a+b),possibleDenominators,
    commonDenominator:common,anyFallUzaPercent:fix(100*30/69),
    anyFallValidPercent:fix(100*nFall/(nFall+nNoFall)),anyFallAllPercent:fix(100*nFall/(nUZA+nMUMC))},
 bibliographic:{hanReferencePdf:[521,538],hanReferenceHtml:[521,532],chowPublisherPages:[521,532]}
},null,2));
