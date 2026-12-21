import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(d) {
  const fixed = (x, n = 8) => +x.toFixed(n);
  const shiftDay = (a,b) => (Date.parse(b+"T00:00:00Z")-Date.parse(a+"T00:00:00Z"))/86400000;
  const decimals = d.csco.pfsFixedMonthDisplayDecimals;
  const half = 0.5 * 10**(-decimals);
  const [a,b] = d.csco.pfsFixedMonthPercent;
  const claim = d.csco.pfsIncreaseClaimPercent;
  const absEnv = [a-half-(b+half), a+half-(b-half)];
  const relativeEnv = [100*((a-half)/(b+half)-1), 100*((a+half)/(b-half)-1)];
  const hr = d.officialStatisticalReview.directorSummaryPFS.hazardRatio;
  const [xm,ym] = d.officialStatisticalReview.directorSummaryPFS.medianMonths;
  const halfM = 0.5 * 10**(-d.csco.pfsMedianDisplayDecimals);
  const medianRatioEnv = [100*((xm-halfM)/(ym+halfM)-1),100*((xm+halfM)/(ym-halfM)-1)];
  const os=d.officialStatisticalReview.directorSummaryOS;
  const sum=d.randomized.reduce((s,x)=>s+x,0), eSum=os.events.reduce((s,x)=>s+x,0);
  return {
    randomizedTotal:sum,
    randomizedTotalAgrees:sum===d.reportedTotal,
    randomizedArmCountsAgreeInHospitalAndJTD: [d.hospitalDigest.randomized,d.jtdSquirePositiveControl.randomized].every(z=>z.every((x,i)=>x===d.randomized[i])),
    officialOSDeathCountTotal:eSum,
    officialOSDeathCrudePercentEachArm:os.events.map((x,i)=>fixed(100*x/d.randomized[i])),
    officialOSDeathCrudePercentNearestIntegerEachArm:os.events.map((x,i)=>Math.round(100*x/d.randomized[i])),
    sixMonthPFS:{
      absoluteDifferencePercentagePoints:a-b,
      relativeChangePercent:fixed(100*(a/b-1)),
      conservativeNearestRoundingAbsoluteDifferenceEnvelope:absEnv.map(x=>fixed(x)),
      conservativeNearestRoundingRelativeChangeEnvelope:relativeEnv.map(x=>fixed(x)),
      printed15WithinAbsoluteEnvelope: claim>=absEnv[0]&&claim<=absEnv[1],
      printed15WithinRelativeEnvelope: claim>=relativeEnv[0]&&claim<=relativeEnv[1]
    },
    medianPFS:{
      absoluteMonthDifference:fixed(xm-ym),
      relativeChangePercent:fixed(100*(xm/ym-1)),
      conservativeNearestRoundingRelativeChangeEnvelope:medianRatioEnv.map(x=>fixed(x)),
      printed15WithinRelativeEnvelope:claim>=medianRatioEnv[0]&&claim<=medianRatioEnv[1]
    },
    pfsHRComplementPercent:fixed(100*(1-hr)),
    enrollment:{
      numberOfDaysBetweenPrintedStarts:shiftDay(d.firstAuthorFormalAbstractBeforeAccessGate.start,d.hospitalDigest.start),
      identicalEndDate:d.firstAuthorFormalAbstractBeforeAccessGate.end===d.hospitalDigest.end,
      primaryAuthorAbstractMonthAgreesWithFDA:d.firstAuthorFormalAbstractBeforeAccessGate.start.slice(0,7)===d.officialStatisticalReview.enrollmentStartMonth,
      hospitalDigestMonthAgreesWithFDA:d.hospitalDigest.start.slice(0,7)===d.officialStatisticalReview.enrollmentStartMonth
    }
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const computed=run(v);
assert.equal(computed.randomizedTotal,1093);
assert.equal(computed.randomizedArmCountsAgreeInHospitalAndJTD,true);
assert.deepEqual(computed.officialOSDeathCrudePercentNearestIntegerEachArm,[77,81]);
assert.equal(computed.sixMonthPFS.absoluteDifferencePercentagePoints,8);
assert.equal(computed.sixMonthPFS.printed15WithinAbsoluteEnvelope,false);
assert.equal(computed.sixMonthPFS.printed15WithinRelativeEnvelope,false);
assert.equal(computed.medianPFS.printed15WithinRelativeEnvelope,false);
assert.equal(computed.pfsHRComplementPercent,15);
assert.equal(computed.enrollment.numberOfDaysBetweenPrintedStarts,181);
assert.equal(computed.enrollment.primaryAuthorAbstractMonthAgreesWithFDA,true);
assert.equal(computed.enrollment.hospitalDigestMonthAgreesWithFDA,false);
const serialized=JSON.stringify(computed,null,2)+"\n";
if(process.argv.includes("--check")){
  assert.equal(serialized,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
}
process.stdout.write(serialized);
