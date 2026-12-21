import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(d) {
  const fixed=(x,n=8)=>+x.toFixed(n);
  const add=xs=>xs.reduce((m,n)=>m+n,0);
  const match=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const pm=d.paramount,j=d.jmen, c=d.csco4013, x=d.dxy560985;
  const [lo,hi]=pm.osPublishedCI;
  const regs=pm.osInductionStartOrigin.regulatoryCI;
  const txa=pm.osRandomOrigin.oneYear,txb=pm.osRandomOrigin.twoYear;
  const rowsByArm=[[txa[0],txb[0]],[txa[1],txb[1]]],rowsByTime=[txa,txb];
  return {
    paramount:{
      beforeRandomization:{initialEnrolled:pm.studyAllEnrolled,induction:pm.induction},
      randomizedTotal:add(pm.randomized),
      pfsIndependentlyReviewedTotal:pm.pfsIndependentReviewed.n,
      pfsIndependentlyReviewedFractionOfRandomized:fixed(pm.pfsIndependentReviewed.n/add(pm.randomized)),
      secondPairCSCOEqualsInductionStartMedians:match(c.secondaryOS,pm.osInductionStartOrigin.medians),
      secondPairCSCOEqualsRandomizationMedians:match(c.secondaryOS,pm.osRandomOrigin.medians),
      sameStartPairInDXY:match(x.secondaryOS,pm.osInductionStartOrigin.medians),
      printedMedianShiftPerArm:pm.osInductionStartOrigin.medians.map((p,i)=>fixed(p-pm.osRandomOrigin.medians[i])),
      pFromASCOReportForSameInductionClock:pm.osInductionStartOrigin.pFromASCOContemporaneousAccount,
      pFromRandomization:pm.osRandomOrigin.p,
      inductionOSHazardRatioIntervalEntirelyBelow1:regs[1]<1,
      riskComplementPercent:{point:fixed(100*(1-pm.osUnadjustedHR)),interval:[fixed(100*(1-hi)),fixed(100*(1-lo))]}
    },
    jmen:{
      randomizedTotal:add(j.randomized),
      chineseMediansMatchFirstArticlePFS:match(j.firstLancetPFS.median,d.chinese2011ASCOMeetingReview.jmenMedians),
      firstArticleMedianOS:j.wholeStudyOS.median,
      emaIndependentMedianPFS:j.independentRegulatoryPFS.median,
      independentSubsetN:j.independentRegulatoryPFS.n,
      independentSubsetGapToRandomized:add(j.randomized)-j.independentRegulatoryPFS.n
    },
    fixedTimeOSPairOrder:{
      fromOfficialLabelsByYear:rowsByTime,
      fromOfficialLabelsByArm:rowsByArm,
      ascoPostPairsFitByYear:match(d.ascoPost2013.oneTwoYearPairsAsPrinted,rowsByTime),
      ascoPostPairsFitByArm:match(d.ascoPost2013.oneTwoYearPairsAsPrinted,rowsByArm)
    }
  };
}
const v=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const out=run(v);
assert.equal(out.paramount.randomizedTotal,539);
assert.equal(out.paramount.secondPairCSCOEqualsInductionStartMedians,true);
assert.equal(out.paramount.secondPairCSCOEqualsRandomizationMedians,false);
assert.deepEqual(out.paramount.printedMedianShiftPerArm,[3,3]);
assert.equal(out.paramount.inductionOSHazardRatioIntervalEntirelyBelow1,true);
assert.equal(out.jmen.randomizedTotal,663);
assert.equal(out.jmen.chineseMediansMatchFirstArticlePFS,true);
assert.equal(out.jmen.independentSubsetGapToRandomized,82);
assert.equal(out.fixedTimeOSPairOrder.ascoPostPairsFitByArm,true);
assert.equal(out.fixedTimeOSPairOrder.ascoPostPairsFitByYear,false);
const serialized=JSON.stringify(out,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(serialized,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(serialized);
