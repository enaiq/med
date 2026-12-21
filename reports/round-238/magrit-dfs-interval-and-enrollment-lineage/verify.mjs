import { readFileSync } from "node:fs";

export function verify(d) {
  const {trial:a,journalChina:b,csco:c,eortc:e}=d;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const sum=xs=>xs.reduce((u,v)=>u+v,0);
  const r=x=>+x.toFixed(6);
  const band=(lo,hi)=>[r(Math.sqrt((lo-.005)*(hi-.005))),r(Math.sqrt((lo+.005)*(hi+.005)))];
  const includes=(v,[lo,hi])=>lo<=v&&v<=hi;
  const overlap=(i,j)=>i[0]<=j[1]&&j[0]<=i[1];
  const hrDisplayInterval=[r(a.noChemotherapyDFS.HR-.005),r(a.noChemotherapyDFS.HR+.005)];
  const primaryBand=band(...a.noChemotherapyDFS.C95);
  const cnBand=band(...b.noChemotherapyDFS.C95);
  const observedAe=a.grade3orHigherCounts.map((n,i)=>100*n/a.treated[i]);
  const out={
    mainCitation:{identity:b.referencedDoi===a.doi,fullGroupExactlyMatches:eq(a.allDFS,b.allDFS),noChemoMedianHRPLowerMatches:eq(a.noChemotherapyDFS.mediansMonths,b.noChemotherapyDFS.mediansMonths)&&a.noChemotherapyDFS.HR===b.noChemotherapyDFS.HR&&a.noChemotherapyDFS.P===b.noChemotherapyDFS.P&&a.noChemotherapyDFS.C95[0]===b.noChemotherapyDFS.C95[0],publishedBounds:[a.noChemotherapyDFS.C95,b.noChemotherapyDFS.C95],absoluteUpperBoundaryGap:r(b.noChemotherapyDFS.C95[1]-a.noChemotherapyDFS.C95[1])},
    conditionalLogSymmetricCheck:{assumption:"ordinary log-symmetric intervals with all displayed inputs rounded to two decimal places",hrDisplayInterval,primaryGeometricCenterDisplayBand:primaryBand,chineseGeometricCenterDisplayBand:cnBand,primaryBandOverlap:overlap(hrDisplayInterval,primaryBand),chineseBandOverlap:overlap(hrDisplayInterval,cnBand)},
    clinicalFields:{fullGroupIntervalIncludesOne:includes(1,a.allDFS.C95),noChemotherapyIntervalIncludesOne:includes(1,a.noChemotherapyDFS.C95),bothPublishedPOverPoint05:a.allDFS.P>.05&&a.noChemotherapyDFS.P>.05},
    enrollment:{randomized:a.randomized,treated:sum(a.treated),treatedByArm:a.treated,randomizedNeverStarted:a.randomized-sum(a.treated),societyNumberEqualsTreated:c.printedEnrollment===sum(a.treated),societyNumberEqualsRandomized:c.printedEnrollment===a.randomized,independentTrialScaleMatches:e.enrolled===a.randomized},
    positiveControl:{grade3PercentComputed:observedAe.map(r),publishedRoundedEqualsReported:eq(observedAe.map(Math.round),a.printedGrade3WholePercent)}
  };
  if(!out.mainCitation.identity||!out.mainCitation.fullGroupExactlyMatches||!out.mainCitation.noChemoMedianHRPLowerMatches||out.mainCitation.absoluteUpperBoundaryGap!==.62||!out.conditionalLogSymmetricCheck.primaryBandOverlap||out.conditionalLogSymmetricCheck.chineseBandOverlap||!Object.values(out.clinicalFields).every(Boolean)||out.enrollment.randomizedNeverStarted!==a.randomizedNeverStarted||!out.enrollment.societyNumberEqualsTreated||out.enrollment.societyNumberEqualsRandomized||!out.enrollment.independentTrialScaleMatches||!out.positiveControl.publishedRoundedEqualsReported)throw Error("Source-field check failed");
  return out;
}

if(process.argv[1]) {
  const x=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
  console.log(JSON.stringify(verify(x),null,2));
}
