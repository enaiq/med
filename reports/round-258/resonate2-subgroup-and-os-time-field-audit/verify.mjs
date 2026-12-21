import assert from 'node:assert/strict';
import fs from 'node:fs';
const read=(n)=>JSON.parse(fs.readFileSync(new URL(n,import.meta.url),'utf8'));
function audit(s){
 const a=s.trial,f=s.final2025,h=s.cnHospital,y=s.fiveYear2020,p=s.cnPharmacy;
 const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
 const flatten=(q,ci)=>[q[0],...ci[0],q[1],...ci[1]];
 const matched=(x,y)=>x.filter((v,i)=>v===y[i]).length;
 const converted=f.overallPfsYears.map(x=>Number((x*12).toFixed(1)));
 const rounded=y.hrAndCI.map(x=>Number(x.toFixed(2)));
 const lo=y.kmOverallSurvivalAt60Percent[1]-.5;
 const r={
   randomizedArmSum:a.n.reduce((n,x)=>n+x,0),
   hospitalArmCountsMatch:same(h.armSizes,a.n),
   pharmacyArmCountsMatch:same(p.armSizes,a.n),
   matchedOverallPfsEstimateAndBoundsCells:matched(flatten(f.overallPfsYears,f.overallPfsCI),flatten(h.overallPfsYears,h.overallPfsCI)),
   matchedSubgroupPfsEstimateAndBoundsCells:matched(flatten(f.subgroupPfsYears,f.subgroupPfsCI),flatten(h.subgroupPfsYears,h.subgroupPfsCI)),
   overallPfsMonthsByUnitConversion:converted,
   convertedPfsMatchesPharmacy:same(converted,p.pfsMedianMonths),
   fiveYearOsHRandCIrounded:rounded,
   roundedHRandCIMatchPharmacy:same(rounded,p.osHrAndCI),
   controlOsMedianColumnMonths:p.printedOsMedianMonths[1],
   printedFootnoteFollowUpMonths:p.footnoteFollowupMonths,
   originalFiveYearMedianFollowUpMonths:y.followupMedianMonths,
   controlFiveYearOsPercent:y.kmOverallSurvivalAt60Percent[1],
   controlPercentLowerBoundUnderRounding:lo,
   sameCurveCannotHaveMedianOsAt60Months:lo>50&&p.printedOsMedianMonths[1]===60
 };
 assert.equal(r.randomizedArmSum,a.randomized);
 assert.ok(r.hospitalArmCountsMatch&&r.pharmacyArmCountsMatch);
 assert.equal(r.matchedOverallPfsEstimateAndBoundsCells,6);
 assert.equal(r.matchedSubgroupPfsEstimateAndBoundsCells,6);
 assert.ok(r.convertedPfsMatchesPharmacy&&r.roundedHRandCIMatchPharmacy);
 assert.equal(r.controlOsMedianColumnMonths,r.printedFootnoteFollowUpMonths);
 assert.equal(r.originalFiveYearMedianFollowUpMonths,r.printedFootnoteFollowUpMonths);
 assert.ok(r.sameCurveCannotHaveMedianOsAt60Months);
 return r;
}
const r=audit(read('./source-values.json'));
assert.deepEqual(r,read('./results.json'));
console.log(JSON.stringify(r,null,2));
