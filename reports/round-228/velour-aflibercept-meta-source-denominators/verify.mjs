import { readFileSync } from 'node:fs';
const verify = d => {
  const sum = xs => xs.reduce((a,b)=>a+b,0);
  const equal = (x,y) => JSON.stringify(x)===JSON.stringify(y);
  const assert = (is,msg) => {if (!is) throw new Error(msg);};
  const {discussion,tables} = d.domestic;
  const {yoshino,velour,chibaudel,li} = d.original;
  const v = discussion.aggregate, vv = velour.aggregate;
  const primaryFingerprints = {
    mediansAndOrr: equal([v.osMedians,v.pfsMedians,v.orrPct],[vv.osMedians,vv.pfsMedians,vv.orrPct]),
    hrAndIntervals: equal([v.osHr,v.osCi,v.pfsHr,v.pfsCi],[vv.osHr,vv.osCi,vv.pfsHr,vv.pfsCi]),
    nominalPrimaryP: equal([v.osP,v.pfsP],[vv.osP,vv.pfsP]),
    orrThresholdCorresponds: Number(vv.orrP)<Number(v.orrP.slice(1))
  };
  assert(discussion.reference===yoshino.reference,"discussion reference");
  assert(velour.reference!==yoshino.reference&&velour.trial!==yoshino.trial,"citation identity");
  assert(discussion.totalN===sum(velour.n)&&discussion.totalN!==yoshino.enrolledN,"discussion denominators");
  assert(Object.values(primaryFingerprints).every(Boolean),"VELOUR fingerprint");
  assert(tables.chibaudel.reference===chibaudel.reference,"ref [7]");
  assert(chibaudel.responseEvaluableN<chibaudel.enrolledN&&chibaudel.enrolledN<sum(tables.chibaudel.n),"VELVET populations");
  assert(tables.li.reference===li.reference&&sum(li.randomizedN)===li.totalN&&li.totalN!==sum(tables.li.n),"AFLAME populations");
  return {
    discussion:{printed:{reference:discussion.reference,n:discussion.totalN},cited:{doi:yoshino.doi,n:yoshino.enrolledN},
      matchingTrial:{reference:velour.reference,trial:velour.trial,n:sum(velour.n),arms:velour.n},primaryFingerprints},
    table2Chibaudel:{printedGroups:tables.chibaudel.n,printedTotal:sum(tables.chibaudel.n),originalEnrolled:chibaudel.enrolledN,
      originalResponseEvaluable:chibaudel.responseEvaluableN,printedMinusEnrolled:sum(tables.chibaudel.n)-chibaudel.enrolledN},
    table2Li:{printedGroups:tables.li.n,printedTotal:sum(tables.li.n),originalGroups:li.randomizedN,originalTotal:sum(li.randomizedN),
      printedMinusOriginalByGroup:tables.li.n.map((n,i)=>n-li.randomizedN[i])}
  };
};
const raw = readFileSync(new URL('./source-values.json', import.meta.url), 'utf8');
process.stdout.write(JSON.stringify(verify(JSON.parse(raw)), null, 2) + '\n');
