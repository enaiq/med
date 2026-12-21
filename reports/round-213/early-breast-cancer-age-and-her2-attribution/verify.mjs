import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(d) {
  const fixed = (x, k=8) => +x.toFixed(k);
  const ageList = ([low,high]) => Array.from({length:high-low+1},(_,i)=>low+i);
  const agesOfficial=ageList(d.ebctcg2005.ageSecondInclusive);
  const agesDomestic=ageList(d.domesticCarrier.ageSecondInclusive);
  const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const add=ns=>ns.reduce((a,b)=>a+b,0);
  function integerWindows(m, p, decimals) {
    const s=10**decimals,c=Math.round(p*s);
    return Array.from({length:m+1},(_,n)=>n)
      .filter(n => 200*s*n >= (2*c-1)*m && 200*s*n < (2*c+1)*m);
  }
  const j=d.perez2007ASCO, k=d.costa2010, c=d.domesticCarrier, m=d.milanCMF1976;
  const [jD,jO]=[j.fourYearDFSPercent,j.fourYearOSPercent];
  return {
    ageBoundary:{
      officialIntegerAgesInSecondBand:agesOfficial.length,
      domesticIntegerAgesInSecondBand:agesDomestic.length,
      agesOutsideDomesticLabelButInSource:agesOfficial.filter(a=>!agesDomestic.includes(a)),
      annualReductionMagnitudesMatch:equal(c.publishedAnnualMortalityReductionPercent,d.ebctcg2005.reportedReductionsPercent),
      neighboringTrialCountMatches2012:c.previousSentenceCountOfTrials===d.ebctcg2012.headlineTrials,
      neighboringPopulationMagnitudeMatches2012:c.previousSentenceApproxNumberOfWomen===d.ebctcg2012.headlineWomenApproximate
    },
    carrierHER2Crosswalk:{
      slaMonMetastaticRandomized: add(d.slamOn2001.armCountsExperimentControl),
      perezEarlyAdjuvantWomen:j.numberEnrolled,
      perezFourYearDFSAbsoluteDifferencePP:fixed(jD[0]-jD[1]),
      perezFourYearDFSAbsoluteDifferenceRoundedIntegerPP:Math.round(jD[0]-jD[1]),
      perezFourYearOSAbsoluteDifferencePP:fixed(jO[0]-jO[1]),
      fourYearDFSPairMatchesTwoEarlyAnalyses:equal(jD,k.fourYearDFSPercent),
      domesticDFS_HRMatchesCosta:c.her2DFS_HR===k.printedDFS_HR,
      domesticDFS_HRMatchesPerezPrintedAbstract:c.her2DFS_HR===j.printedDFS_HR,
      domesticOS_PMatchesCosta:c.her2OS_P===k.printedOS_P,
      domesticOS_PMatchesPerezPrintedAbstract:c.her2OS_P===j.printedOS_P,
      complementOfCostaDFS_HRPercent:fixed(100*(1-k.printedDFS_HR))
    },
    initialCMFPublicPositiveControl:{
      randomizedTotal:add(m.armCountsObservationAndTrial),
      conditionalOrdinaryIntegerCountsByDisplayedFailureRate:m.armCountsObservationAndTrial.map((a,i)=>integerWindows(a,m.firstReportTreatmentFailurePercent[i],m.percentDecimals[i]))
    }
  };
}

const data=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const out=run(data);
assert.deepEqual(out.ageBoundary.agesOutsideDomesticLabelButInSource,[60,61,62,63,64,65,66,67,68,69]);
assert.equal(out.carrierHER2Crosswalk.perezFourYearDFSAbsoluteDifferencePP,12.8);
assert.equal(out.carrierHER2Crosswalk.perezFourYearOSAbsoluteDifferencePP,3.2);
assert.equal(out.carrierHER2Crosswalk.domesticOS_PMatchesCosta,true);
assert.equal(out.carrierHER2Crosswalk.domesticOS_PMatchesPerezPrintedAbstract,false);
assert.equal(out.carrierHER2Crosswalk.slaMonMetastaticRandomized,469);
assert.deepEqual(out.initialCMFPublicPositiveControl.conditionalOrdinaryIntegerCountsByDisplayedFailureRate,[[43],[11]]);
const serialized=JSON.stringify(out,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(serialized,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(serialized);
