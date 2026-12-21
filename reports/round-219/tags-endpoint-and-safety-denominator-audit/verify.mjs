import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(x) {
  const a=x.tagSAuthor,m=x.EMA,j=x.japaneseSociety;
  const S=r=>r.reduce((u,v)=>u+v,0);
  const same=(u,v)=>JSON.stringify(u)===JSON.stringify(v);
  function C(n,k) {
    if(k<0||k>n)return 0n;
    k=Math.min(k,n-k);
    let c=1n;
    for(let i=1;i<=k;i++)c=c*BigInt(n-k+i)/BigInt(i);
    return c;
  }
  function fisher(k1,k2,n1,n2) {
    const k=k1+k2;
    const w=i=>C(n1,i)*C(n2,k-i);
    const obs=w(k1),den=C(n1+n2,k);
    let sum=0n;
    for(let i=Math.max(0,k-n2);i<=Math.min(n1,k);i++){const y=w(i);if(y<=obs)sum+=y;}
    return Number(sum)/Number(den);
  }
  const pct=(k,n,p)=>+(100*k/n).toFixed(p);
  const odds=m.table18CR.map((v,i)=>v+m.table18PR[i]);
  const ctrl=odds.map((v,i)=>v+m.table18SD[i]);
  const [n1,n2]=m.table18TRPopulation;
  const orp=fisher(...odds,n1,n2), dcp=fisher(...ctrl,n1,n2);
  const q=(arr,ns,p)=>arr.map((y,i)=>pct(y,ns[i],p));
  return {
   population:{
      randomized:S(a.randomized),safety:S(a.asTreated),response:S(a.responsePopulation),
      chinaPrintedMonthsEqualAuthorMedian:same(a.medianOSMonths,x.chinaHealthPublisher.printedOSMonths),
      domesticPositiveControlMatchesMedian:same(a.medianOSMonths,x.positiveDomesticAnchor.os)
   },
   response:{
      ORRCounts:odds,DCRCounts:ctrl,
      ORRPercent:q(odds,m.table18TRPopulation,1),
      DCRPercent:q(ctrl,m.table18TRPopulation,1),
      FisherTwoSidedORR:orp,FisherTwoSidedDCR:dcp,
      ORRPMatchesEMA:+orp.toFixed(4)===m.ORRPrintedFisherP,
      DCRAtPrintedThreshold:dcp<m.DCRPrintedFisherUpperLimit
   },
   safety:{
      printedJapaneseFractionsRawPercent:q(j.printedFractionNumerators,j.denominators,8),
      printedJapaneseFractionsRoundedWhole:q(j.printedFractionNumerators,j.denominators,0),
      authorSafetyFractionsRawPercent:q(a.allCauseGrade3PlusEvents,a.asTreated,8),
      authorSafetyFractionsRoundedWhole:q(a.allCauseGrade3PlusEvents,a.asTreated,0),
      sameActualEventNumerators:same(j.printedFractionNumerators,a.allCauseGrade3PlusEvents),
      japanesePrintedDenominatorEqualsRandomized:same(j.denominators,a.randomized),
      authorSafetyDenominatorMatchesEMA:same(a.asTreated,m.table24TreatedPopulation)
   }
  };
}

const x=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const r=run(x);
assert.equal(r.population.randomized,507);
assert.equal(r.population.safety,503);
assert.equal(r.population.response,435);
assert.equal(r.response.ORRPMatchesEMA,true);
assert.equal(r.response.DCRAtPrintedThreshold,true);
assert.deepEqual(r.response.ORRCounts,[13,3]);
assert.deepEqual(r.response.DCRCounts,[128,21]);
assert.deepEqual(r.safety.printedJapaneseFractionsRoundedWhole,[79,57]);
assert.deepEqual(r.safety.authorSafetyFractionsRoundedWhole,[80,58]);
assert.equal(r.safety.sameActualEventNumerators,true);
const out=JSON.stringify(r,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(out,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(out);
