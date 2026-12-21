import assert from 'node:assert/strict';
import fs from 'node:fs';
const read=n=>JSON.parse(fs.readFileSync(new URL(n,import.meta.url),'utf8'));
function audit(s){
 const t=s.trial,c=s.chineseTranslation,e=s.ascoAnnual,w=s.chineseReview;
 const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const round6=x=>Number(x.toFixed(6));
 const [x,y]=t.medianOsMonths,d=t.roundingIncrementMonths/2;
 const rnd=[round6(100*((x-d)/(y+d)-1)),round6(100*((x+d)/(y-d)-1))];
 const r={randomizedSum:t.n[0]+t.n[1],
  medianMonthDifference:round6(x-y),
  relativeMedianIncreasePercent:round6(100*(x/y-1)),
  outerBoundsUnderNearestTenthRoundingPercent:rnd,
  publishedThirtyOutsideMedianBounds:c.describedIncreasePercent>rnd[1],
  firstRelativeHazardReductionPercent:round6(100*(1-t.hr)),
  medianPairsMatch:[c.medianOsMonths,e.medianOsMonths,w.medianOsMonths].every(z=>same(z,t.medianOsMonths)),
  englishChineseAnnualPercentMatch:c.describedIncreasePercent===e.describedIncreasePercent,
  abstractAndDomesticReferenceVolumes:[t.volume,w.referencePrintedVolume],
  issueAndPagesMatch:t.issue===w.referencePrintedIssue&&same(t.pages,w.referencePrintedPages)};
 assert.equal(r.randomizedSum,t.total);
 assert.equal(r.medianMonthDifference,2.4);
 assert.ok(r.publishedThirtyOutsideMedianBounds&&r.medianPairsMatch&&r.englishChineseAnnualPercentMatch);
 assert.equal(r.firstRelativeHazardReductionPercent,c.describedIncreasePercent);
 assert.deepEqual(r.abstractAndDomesticReferenceVolumes,[376,76]);
 assert.ok(r.issueAndPagesMatch);
 return r;
}
const r=audit(read('./source-values.json'));
assert.deepEqual(r,read('./results.json'));
console.log(JSON.stringify(r,null,2));
