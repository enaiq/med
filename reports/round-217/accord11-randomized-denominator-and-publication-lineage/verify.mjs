import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(x) {
  const a=x.authorFinal, c=x.consensus2016, h=x.pkucNews, m=x.formalMPathControl;
  const S=u=>u.reduce((p,q)=>p+q,0);
  const E=(u,v)=>JSON.stringify(u)===JSON.stringify(v);
  const n=S(a.randomizedArms);
  return {
    population:{
      sourceRandomized:n,
      sourceSafety:S(a.safetyArms),
      authorInterimCount:x.authorInterim.enrolledByReport,
      consensusPrintedRandomized:c.randomizedPrinted,
      randomizedCountDifference:n-c.randomizedPrinted,
      consensusShareOfSourceRandomized:+(c.randomizedPrinted/n).toFixed(9),
      hospitalPrintedRandomizedMatches:n===h.randomizedPrinted
    },
    sameTrialEarlyFields:{
      consensusOSMediansMatch:E(c.overallSurvivalMedians,a.overallSurvivalMedians),
      consensusOSComparisonMatches:c.osPComparison===a.osPComparison&&c.osPThreshold===a.osPThreshold,
      hospitalOSMediansAndHRMatch:E(h.overallSurvivalMedians,a.overallSurvivalMedians)&&h.osHazardRatio===a.osHazardRatio,
      hospitalPFSAndORRMatch:E(h.pfsMedians,a.pfsMedians)&&E(h.orrPercent,a.orrPercent),
      hospitalOSPPrintedBoundsDisjoint:
        h.osPThreshold===a.osPThreshold&&h.osPComparison===">"&&a.osPComparison==="<",
      hospitalNamesMatch: h.trialNamePrinted===a.trialNames.join("/")
    },
    independentMPACTControl:{
      consensusMatchesCitedLongVersion:E(m.chinaConsensusMedians,m.primarySourceLateMedians),
      consensusMatchesEarlyVersion:E(m.chinaConsensusMedians,m.primarySourceEarlyMedians)
    }
  };
}

const x=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const r=run(x);
assert.equal(r.population.sourceRandomized,342);
assert.equal(r.population.sourceSafety,336);
assert.equal(r.population.randomizedCountDifference,18);
assert.equal(r.population.hospitalPrintedRandomizedMatches,true);
assert.equal(r.sameTrialEarlyFields.consensusOSMediansMatch,true);
assert.equal(r.sameTrialEarlyFields.consensusOSComparisonMatches,true);
assert.equal(r.sameTrialEarlyFields.hospitalOSMediansAndHRMatch,true);
assert.equal(r.sameTrialEarlyFields.hospitalPFSAndORRMatch,true);
assert.equal(r.sameTrialEarlyFields.hospitalOSPPrintedBoundsDisjoint,true);
assert.equal(r.sameTrialEarlyFields.hospitalNamesMatch,false);
assert.equal(r.independentMPACTControl.consensusMatchesCitedLongVersion,true);
assert.equal(r.independentMPACTControl.consensusMatchesEarlyVersion,false);
const s=JSON.stringify(r,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(s,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(s);
