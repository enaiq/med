import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(x){
  const q=x.journal2025, s=x.sharp, a=x.asiaPacific, c=x.consensus2023;
  const power=10**q.percentageDecimals;
  const shown=q.grade3or4TreatmentRelatedRatesPercent.map(y=>Math.round(y*power));
  const near=(k,n,t)=>(2*t-1)*n<=200*power*k&&200*power*k<(2*t+1)*n;
  const get=(n)=>shown.map(t=>Array.from({length:n+1},(_,k)=>k).filter(k=>near(k,n,t)));
  const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const add=(r)=>r.reduce((x,y)=>x+y,0);
  const safetyN=a.experimentalSafetyDenominator;
  const rands=a.randomizedArms[0], sr=s.randomizedArms[0], ss=s.safetyArmsFDA[0];
  const options=Object.fromEntries([safetyN,rands,ss,sr,298].map(n=>[n,get(n)]));
  return {
    sharpRoles:{
      randomized:add(s.randomizedArms),
      safety:add(s.safetyArmsFDA),
      allACompatibleWithFda:s.fdaReportedTotalClassC===0&&
        s.fdaDisplayedBaselineClassBPercent.every(p=>p===0)&&
        s.fdaDisplayedBaselineClassAPercent.every(p=>p===100),
      aPercentByArm:s.fdaDisplayedBaselineClassAPercent,
      bPercentByArm:s.fdaDisplayedBaselineClassBPercent,
      cTotal:s.fdaReportedTotalClassC
    },
    asiaPacificRoles:{
      initial:a.initiallyEnrolled,
      randomized:add(a.randomizedArms),
      experimentalRandomized:rands,
      experimentalSafety:safetyN
    },
    eventAudit:{
      asiaPacificOriginalCountsReproduceAllThree:
        a.grade3or4TreatmentRelatedCountsInExperimentalArm.every((k,i)=>near(k,safetyN,shown[i])),
      asiaPacificRawPercent:a.grade3or4TreatmentRelatedCountsInExperimentalArm.map(k=>+(100*k/safetyN).toFixed(8)),
      uniqueAtAsiaPacificExperimentalSafetyN:options[safetyN].every(r=>r.length===1),
      cellsByDenominator:options,
      allRatesCompatibleAtPublishedSharpExperimentalSafetyN:options[ss].every(r=>r.length>0),
      allRatesCompatibleAtPublishedSharpExperimentalRandomizedN:options[sr].every(r=>r.length>0)
    },
    consensusControl:{
      sharpCountsAndTTPMatch:equal(c.sharpArms,s.randomizedArms)&&equal(c.sharpMTTP,s.radiologicTimeToProgressionMonths),
      asiaPacificCountsAndTTPMatch:equal(c.orientalArms,a.randomizedArms)&&equal(c.orientalMTTP,a.timeToProgressionMonths)
    }
  };
}

const r=run(JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8")));
assert.equal(r.sharpRoles.randomized,602);
assert.equal(r.sharpRoles.safety,599);
assert.equal(r.sharpRoles.allACompatibleWithFda,false);
assert.equal(r.asiaPacificRoles.randomized,226);
assert.equal(r.asiaPacificRoles.experimentalSafety,149);
assert.deepEqual(r.eventAudit.cellsByDenominator[149],[[16],[9],[5]]);
assert.deepEqual(r.eventAudit.cellsByDenominator[298],[[32],[18],[10]]);
assert.equal(r.eventAudit.allRatesCompatibleAtPublishedSharpExperimentalSafetyN,false);
assert.equal(r.eventAudit.allRatesCompatibleAtPublishedSharpExperimentalRandomizedN,false);
assert.equal(r.consensusControl.sharpCountsAndTTPMatch,true);
assert.equal(r.consensusControl.asiaPacificCountsAndTTPMatch,true);
const out=JSON.stringify(r,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(out,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(out);
