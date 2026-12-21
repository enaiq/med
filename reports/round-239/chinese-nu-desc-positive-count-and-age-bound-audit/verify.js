'use strict';
const fs = require('node:fs');
const path = require('node:path');
const d = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const sum = a => a.reduce((x,y)=>x+y, 0);
const pct = (a,b) => 100*a/b;
const one = x => Number(x.toFixed(1));
const text = (test, message) => { if (!test) throw new Error(message); };
function mcnemarExact2(b,c) {
  let n=b+c, value=2**(-n), tail=value;
  for(let k=1;k<=Math.min(b,c);k++) { value*=(n-k+1)/k; tail+=value; }
  return Math.min(1, 2*tail);
}
const y=d.yang,t2=y.table2;
const thresholds=y.table3.thresholds.map(z=>{
  const [tp,fn,fp,tn]=z.cells;
  const referencePos=tp+fn, referenceNeg=fp+tn;
  const scalePos=tp+fp, scaleNeg=fn+tn;
  const sensitivityPct=pct(tp,referencePos), specificityPct=pct(tn,referenceNeg);
  const rateMatches=[one(sensitivityPct)===z.printedSensitivityPct,one(specificityPct)===z.printedSpecificityPct];
  text(sum(z.cells)===y.n && referencePos===t2.referencePos && referenceNeg===t2.referenceNeg, 'Reference marginal');
  text(rateMatches.every(Boolean), 'Reported sensitivity/specificity');
  return {threshold:z.threshold,referencePos,referenceNeg,scalePos,scaleNeg,scalePositivePct:pct(scalePos,y.n),sensitivityPct,specificityPct,rateMatches,mcnemarExactTwoSidedP:mcnemarExact2(fn,fp)};
});
const [lo,hi]=thresholds;
const contrast=thresholds.find(x=>x.threshold===y.declaredThreshold);
const table2PositivePct=pct(t2.scalePos,y.n);
const roundedRateMatches=[one(table2PositivePct)===t2.printedScalePosPct,one(pct(t2.referencePos,y.n))===t2.printedReferencePosPct];
const countBetweenAdjacentRawIntegerThresholds=(hi.threshold===lo.threshold+1 && hi.scalePos<t2.scalePos && t2.scalePos<lo.scalePos);
text(countBetweenAdjacentRawIntegerThresholds && roundedRateMatches.every(Boolean), 'Scale count comparison');
const a=y.table1ReferenceNegative;
const n=sum(a.sexCounts);
const half=.5*10**(-a.decimals);
const meanUpper=Number((a.mean+half).toFixed(10)), plusMinusLower=Number((a.plusMinus-half).toFixed(10));
const lowerAge=y.ageInclusionMin;
const deltaUpper=Number((meanUpper-lowerAge).toFixed(10));
const conservativeSDUpperAtTableN=Math.sqrt(n)*deltaUpper;
const conservativeSDUpperAtFullCohortN=Math.sqrt(y.n)*deltaUpper;
const conservativeSEUpper=deltaUpper;
text(n===t2.referenceNeg && plusMinusLower>conservativeSDUpperAtFullCohortN && plusMinusLower>conservativeSEUpper, 'Age bound');
const z=d.zhou;
const zhouPositiveControls=z.statusCounts.map((x,i)=>({count:x,percentage:pct(x,z.n),printedPercentage:z.printedPctWithOneDecimal[i],matches:z.printedPctWithOneDecimal[i]===null?null:one(pct(x,z.n))===z.printedPctWithOneDecimal[i]}));
text(sum(z.statusCounts)===z.n && zhouPositiveControls.every(x=>x.matches!==false), 'Zhou denominator');
console.log(JSON.stringify({yang:{table2PositivePct,table2TwoRatesCompatibleWithOneDecimalAndTrailingZero:roundedRateMatches,thresholds,table2MinusDeclaredThresholdCount:t2.scalePos-contrast.scalePos,table2MinusDeclaredThresholdPctPoints:pct(t2.scalePos-contrast.scalePos,y.n),countBetweenAdjacentRawIntegerThresholds,age:{tableGroupN:n,lowerAge,meanUpper,plusMinusLower,conservativeSDUpperAtTableN,conservativeSDUpperAtFullCohortN,conservativeSEUpper,lowerBoundExceedsAllOrdinaryBounds:true}},zhou:{n:z.n,statusCountsSum:sum(z.statusCounts),zhouPositiveControls}},null,2));
