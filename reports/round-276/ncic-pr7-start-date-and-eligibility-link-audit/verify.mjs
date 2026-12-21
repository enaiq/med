import { readFileSync } from 'node:fs';

function verify(e) {
  const [,cn,org,reg,j] = [null, ...e.sources.map(o=>o.observed)];
  const month = (d) => { const [y,m] = d.split('-').map(Number); return y*12 + m - 1; };
  const startDeltaMonths = month(org.activation) - month(cn.startMonth);
  const closureDeltaMonths = month(org.closure) - month(cn.endMonth);
  const designSpanMonths = [month(cn.endMonth)-month(cn.startMonth), month(org.closure)-month(org.activation)];
  const fieldRows = [false,true].flatMap(a=>[false,true].map(b=>({a,b,printed_or:a||b,registry_and:a&&b})));
  const out = {startDeltaMonths,closureDeltaMonths,designSpanMonths,
    actualStartRecordAgrees: org.activation === reg.startActual,
    groupSum:j.intermittent+j.continuous, originalAndTeachingCountsAgree:cn.participants===j.randomizedTotal && j.intermittent+j.continuous===j.randomizedTotal,
    medianFollowUpAgrees:cn.followUpMedianYears===j.followUpMedianYears, fieldRows, discordantSchematicRows:fieldRows.filter(r=>r.printed_or!==r.registry_and).length};
  if(out.startDeltaMonths!==96 || out.closureDeltaMonths!==0 || !out.actualStartRecordAgrees || !out.originalAndTeachingCountsAgree || !out.medianFollowUpAgrees || out.discordantSchematicRows!==2) throw new Error('evidence invariant');
  return out;
}

const evidence=JSON.parse(readFileSync(new URL('evidence.json', import.meta.url), 'utf8'));
process.stdout.write(JSON.stringify(verify(evidence),null,2)+'\n');
