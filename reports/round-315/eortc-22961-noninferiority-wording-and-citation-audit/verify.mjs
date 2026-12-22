import { readFileSync } from 'node:fs';

const evidence = JSON.parse(readFileSync(new URL('./evidence.json', import.meta.url), 'utf8'));
function verify(d) {
  const p = d.populations;
  const sameArms = p.originalArms.length === p.guangxiTableArms.length &&
    p.originalArms.every((v, i) => v === p.guangxiTableArms[i]);
  return {
    estimand: d.field.name,
    comparison: d.field.comparison,
    abstractOperator: d.field.abstract,
    methodsOperator: d.field.body,
    separatesDirections: d.field.abstract === '>' && d.field.body === '≤',
    originalRandomizedTotal: p.originalArms.reduce((a, b) => a + b, 0),
    registeredMinusRandomized: p.registered - p.randomized,
    citedTableMatchesBothArms: sameArms,
    published: d.publishedResult,
  };
}
const result = verify(evidence);
if (!result.separatesDirections || !result.citedTableMatchesBothArms ||
    result.originalRandomizedTotal !== evidence.populations.randomized) {
  throw new Error('article role comparison');
}
process.stdout.write(JSON.stringify(result, null, 2) + '\n');
