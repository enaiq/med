import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(d) {
  const fixed = (x,n=8) => +x.toFixed(n);
  const add = xs => xs.reduce((p,q)=>p+q,0);
  const same = (a,b) => JSON.stringify(a)===JSON.stringify(b);
  const alpha95Z = 1.959963984540054;
  function normalTwoSidedP(z) {
    const x = Math.abs(z)/Math.SQRT2;
    let term=x,acc=x;
    for(let k=1;k<=42;k++){term *= -x*x/k; acc+=term/(2*k+1);}
    return 1-2*acc/Math.sqrt(Math.PI);
  }
  const a=d.ariser, s=d.sageReview, m=a.exploratoryHighCAIX;
  const [l,h]=m.interval;
  const lh=x=>-Math.log(x);
  const se=(lo,hi)=>(Math.log(hi)-Math.log(lo))/(2*alpha95Z);
  const p=(hr,lo,hi)=>normalTwoSidedP(lh(hr)/se(lo,hi));
  const wH=0.5*10**(-m.printedHRDecimalPlaces), wC=0.5*10**(-m.printedCIDecimalPlaces);
  const loP=p(m.estimate-wH,l+wC,h-wC), hiP=p(m.estimate+wH,l-wC,h+wC);
  const at=a.plannedEnrollment;
  const arSum=add(a.actualRandomized), atlSum=add(d.atlasFirstReportBeforeGate.arms);
  return {
    enrollment:{
      ariserPlannedTotal:at,
      ariserPlannedPerGroup:at/2,
      ariserActualRandomizedTotal:arSum,
      ariserActualSafetyTotal:add(a.safety),
      conferencePlanColumnEqualsActual:d.cnConference.ariserPopulation===arSum,
      conferencePlanColumnMinusOriginalPlan:d.cnConference.ariserPopulation-at,
      atlasActualRandomizedTotal:atlSum,
      ariserMinusAtlasRandomized:arSum-atlSum
    },
    sourceFieldFingerprint:{
      cnPrintedDFSMonthsEqualARISERFirstArmMedian:d.cnMedSci.value===a.centralDFS.medianMonths[0],
      sageATLASOSPairEqualsARISERDFSMedianPair:same(s.atlasOSPrintedMonths,a.centralDFS.medianMonths),
      sageATLASOSParentheticalEqualsARISERFirstArmDFSIQR:same(s.atlasFirstArmPrintedRange,a.centralDFS.medianFirstArmIQR),
      sageATLASOSPairEqualsARISEROSMedianPair:same(s.atlasOSPrintedMonths,a.overallSurvival.medianMonths),
      sageARISERSubgroupSameEstimateAndCI:s.ariserHighThresholdHR===m.estimate&&same(s.ariserHighThresholdCI,m.interval),
      ratioOfSageToOriginalP:s.ariserHighThresholdP/m.printedP
    },
    exploratoryARISERLogWaldCheck:{
      seInferredFromCIWidth:fixed(se(l,h)),
      twoSidedPAtPrintedValues:fixed(p(m.estimate,l,h)),
      conservativeNearestTwoDecimalPEnvelope:[fixed(loP),fixed(hiP)],
      originalPInsideEnvelope:m.printedP>=loP&&m.printedP<=hiP,
      sagePInsideEnvelope:s.ariserHighThresholdP>=loP&&s.ariserHighThresholdP<=hiP
    },
    olderASCOComparison:{
      olderThresholdOnJAMAScale:100*d.ariserEarlierASCO.highThreshold,
      equalBoundaryIncludedInOlderReport:d.ariserEarlierASCO.thresholdIncludesEquality,
      equalBoundaryIncludedInJAMA:m.thresholdIncludesEquality,
      olderHR:d.ariserEarlierASCO.estimate,
      matureHR:m.estimate
    }
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const computed=run(v);
assert.equal(computed.enrollment.ariserActualRandomizedTotal,864);
assert.equal(computed.enrollment.conferencePlanColumnMinusOriginalPlan,8);
assert.equal(computed.enrollment.atlasActualRandomizedTotal,724);
assert.equal(computed.sourceFieldFingerprint.sageATLASOSPairEqualsARISERDFSMedianPair,true);
assert.equal(computed.sourceFieldFingerprint.sageATLASOSParentheticalEqualsARISERFirstArmDFSIQR,true);
assert.equal(computed.sourceFieldFingerprint.sageATLASOSPairEqualsARISEROSMedianPair,false);
assert.equal(computed.exploratoryARISERLogWaldCheck.originalPInsideEnvelope,true);
assert.equal(computed.exploratoryARISERLogWaldCheck.sagePInsideEnvelope,false);
const serialized=JSON.stringify(computed,null,2)+"\n";
if(process.argv.includes("--check")){
  assert.equal(serialized,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
}
process.stdout.write(serialized);
