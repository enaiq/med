import assert from 'node:assert/strict';
import fs from 'node:fs';
const read = (name) => JSON.parse(fs.readFileSync(new URL(name, import.meta.url), 'utf8'));
function audit(s) {
  const a=s.chinaA,b=s.chinaB,j=s.jco,k=s.jama,r=s.eortc;
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const counts={
    randomArmSum:j.arms.reduce((x,y)=>x+y,0),
    registryAccrual:r.registryAccrual,
    eligible:j.eligible,
    randomizedMinusEligible:j.randomized-j.eligible,
    separatelyPublishedHighRiskCohorts:[j.localHigh.n,j.centralHigh.n]
  };
  const fingerprints={
    originalAggregateRfs:[...j.rfs3,...j.rfs5],
    chinaA:[...a.rfs3,...a.rfs5],
    chinaB:[...b.rfs3,...b.rfs5],
    matchingCellsA:[...a.rfs3,...a.rfs5].filter((x,i)=>x===[...j.rfs3,...j.rfs5][i]).length,
    matchingCellsB:[...b.rfs3,...b.rfs5].filter((x,i)=>x===[...j.rfs3,...j.rfs5][i]).length,
    aggregateRfsArmDifferencePercentagePoints:[j.rfs3[0]-j.rfs3[1],j.rfs5[0]-j.rfs5[1]],
    independentIffsRoles:{overall:j.iffs5,localHigh:j.localHigh.iffs5,centralHigh:j.centralHigh.iffs5}
  };
  const cited={
    aParagraphClosingReferenceIsJoensuu:a.reference13Doi===k.doi,
    bDirectReferenceIsCasali:b.reference13Doi===j.doi,
    registeredTrialsAreDifferent:r.id!==k.id,
    reportingYears:[a.studyPublishedYear,b.studyPublishedYear,j.yearOnline,j.yearIssue]
  };
  assert.equal(counts.randomArmSum,j.randomized);
  assert.equal(counts.registryAccrual,j.randomized);
  assert.equal(counts.randomizedMinusEligible,73);
  assert.ok(counts.separatelyPublishedHighRiskCohorts.every(n=>n<counts.eligible));
  assert.ok(same(fingerprints.originalAggregateRfs,fingerprints.chinaA));
  assert.ok(same(fingerprints.originalAggregateRfs,fingerprints.chinaB));
  assert.equal(fingerprints.matchingCellsA,4);
  assert.equal(fingerprints.matchingCellsB,4);
  assert.deepEqual(fingerprints.aggregateRfsArmDifferencePercentagePoints,[18,6]);
  assert.ok(cited.aParagraphClosingReferenceIsJoensuu&&cited.bDirectReferenceIsCasali&&cited.registeredTrialsAreDifferent);
  assert.deepEqual(cited.reportingYears,[2016,2015,2015,2015]);
  return {counts,fingerprints,cited};
}
const r = audit(read('./source-values.json'));
assert.deepEqual(r, read('./results.json'));
console.log(JSON.stringify(r,null,2));
