import { readFileSync } from 'node:fs';

const dataset = JSON.parse(readFileSync(new URL('./evidence.json', import.meta.url), 'utf8'));
function verify(d) {
  const [authorAbstract, authorFull, hospital, review] = d.rows;
  const eq = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
  return {
    confidenceLevelsInSourceOrder: d.rows.map(r => r.level),
    hospitalBoundsMatchAuthorAbstract: eq(hospital.ci, authorAbstract.ci),
    reviewBoundsMatchAuthorFull: eq(review.ci, authorFull.ci),
    roundingFullToAbstract: eq(authorFull.ci.map(v => Math.round(v * 100) / 100), authorAbstract.ci),
    commonHR: d.rows.every(r => r.hr === authorAbstract.hr) ? authorAbstract.hr : null,
    commonP: d.rows.every(r => r.p === authorAbstract.p) ? authorAbstract.p : null,
    commonMedians: d.rows.every(r => eq(r.medians, authorAbstract.medians)) ? authorAbstract.medians : null,
    publishedTotal: d.trial.publishedTotal
  };
}
const result = verify(dataset);
if (result.confidenceLevelsInSourceOrder.join(',') !== '90,90,95,95' ||
    !result.hospitalBoundsMatchAuthorAbstract || !result.reviewBoundsMatchAuthorFull ||
    !result.roundingFullToAbstract || result.commonHR === null || result.commonP === null ||
    result.commonMedians === null) throw new Error('printed field mismatch');
process.stdout.write(JSON.stringify(result, null, 2) + '\n');
