import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
const {domestic:d,original:o,commonOrder}=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const p10k=(s)=>{const m=/^0\.(\d{1,4})$/.exec(s);assert.ok(m);return Number(m[1].padEnd(4,'0'));};
const b=p10k(d.pOS), a=p10k(o.pOS);
assert.equal(b,110);assert.equal(a,11);assert.equal(b,10*a);
assert.deepEqual(o.osComparison,[0,1]);
const checks={};
for(const k of ['osMonths','pfsMonths','orrPercent']){
  assert.equal(d[k].length,commonOrder.length);
  assert.deepEqual(d[k],o[k]);
  checks[k]=o[k].length;
}
assert.equal(o.randomized,829);assert.equal(d.reference,45);assert.equal(d.table,4);
assert.notEqual(d.settingLabel,o.setting);
assert.ok(p10k(o.pfsAndOrrFirstContrastUpperExclusive)<p10k(d.pfsAndOrrFirstContrastUpperExclusive));
console.log(JSON.stringify({comparison:o.osComparison.map(i=>commonOrder[i]),osP:{domestic:d.pOS,original:o.pOS,ratio:b/a,absoluteDifference:((b-a)/10000).toFixed(4)},matchingOutcomeCells:checks,totalMatchingOutcomeCells:Object.values(checks).reduce((s,n)=>s+n,0),settings:{caption:d.settingLabel,authorAbstract:o.setting},originalRandomized:o.randomized},null,2));
