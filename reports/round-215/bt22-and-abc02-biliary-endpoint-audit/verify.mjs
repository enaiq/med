import {readFileSync} from "node:fs";
import {strict as assert} from "node:assert";

function run(d) {
  const fixed=(x,n=8)=>+x.toFixed(n);
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const add=xs=>xs.reduce((x,y)=>x+y,0);
  function choose(n,k) {
    if(k<0||k>n)return 0n;
    k=Math.min(k,n-k);
    let c=1n;
    for(let i=1;i<=k;i++)c=c*BigInt(n-k+i)/BigInt(i);
    return c;
  }
  function hypergeom(b,c,d,e) {
    const n=b+c,t=d+e,k=b+d;
    const denominator=choose(n+t,k);
    const x=(i)=>choose(n,i)*choose(t,k-i);
    const observed=x(b), min=Math.max(0,k-t), max=Math.min(n,k);
    let exact=0n,right=0n;
    for(let i=min;i<=max;i++){
      const mass=x(i);
      if(mass<=observed) exact+=mass;
      if(i>=b) right+=mass;
    }
    return [Number(exact)/Number(denominator),Number(right)/Number(denominator)];
  }
  function pNormal(z) {
    const x=Math.abs(z)/Math.SQRT2;
    let t=x,s=x;
    for(let k=1;k<=40;k++){t*=-x*x/k;s+=t/(2*k+1);}
    return 1-2*s/Math.sqrt(Math.PI);
  }
  function ordinaryLogWald(hr,lo,hi){
    const se=(Math.log(hi)-Math.log(lo))/(2*1.959963984540054);
    return pNormal(Math.log(hr)/se);
  }
  const t=d.bt22, cn=d.cnBT22;
  const f=10**t.responsePercentDecimals;
  const candidates=t.analysedArmsConfirmedInAuthorMeta.map((n,i)=>{
    const q=Math.round(t.responsePercent[i]*f);
    return Array.from({length:n+1},(_,k)=>k).filter(k=>(2*q-1)*n<=200*f*k&&200*f*k<(2*q+1)*n);
  });
  const [a,b]=candidates.map(c=>c[0]), [x,y]=t.analysedArmsConfirmedInAuthorMeta;
  const [ff,right]=hypergeom(a,x-a,b,y-b);
  const os=ordinaryLogWald(t.overallSurvivalHR,...t.overallSurvivalInterval);
  const pfs=ordinaryLogWald(t.pfsHR,...t.pfsInterval);
  return {
    bt22Enrollment:{randomized:t.randomized,analyzed:add(t.analysedArmsConfirmedInAuthorMeta),excludedCountDifference:t.randomized-add(t.analysedArmsConfirmedInAuthorMeta)},
    endpointMatching:{
      chineseSecondMedianEqualsOriginalPFS:eq(cn.secondTimeToEventMedians,t.pfsMedian),
      chineseOSMedianEqualsOriginalOS:eq(cn.overallSurvivalMonths,t.overallSurvivalMedians),
      sameSecondEndpointTerm:cn.secondEndpointName===t.secondEndpointName,
      abc02SameNumbersAsOriginalMedians:eq(d.abc02Translation.chineseMonths,d.abc02.osMedians)
    },
    comparisons:{
      originalOSIntervalContains1:t.overallSurvivalInterval[0]<1&&t.overallSurvivalInterval[1]>1,
      originalPFSIntervalContains1:t.pfsInterval[0]<1&&t.pfsInterval[1]>1,
      approximateOrdinaryLogWaldTwoSidedPFromPrintedHRAndInterval:[fixed(os),fixed(pfs)],
      uniqueCompatibleResponsesByArm:candidates,
      crudeResponsesPercent:[fixed(100*a/x),fixed(100*b/y)],
      responseFisherTwoSidedP:fixed(ff),
      responseFisherOneSidedAlternativeFirstArmHigherP:fixed(right)
    },
    authorMetaRole:{
      underlyingRandomizedIfAddedAcrossDistinctTrials:add(d.abc02.randomized)+t.randomized,
      combinedAnalyzedIfAddedAcrossDistinctTrials:add(d.abc02.randomized)+t.originalAnalyzedTotal,
      byArmAnalyzed:[d.abc02.randomized[0]+x,d.abc02.randomized[1]+y]
    }
  };
}

const v=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const o=run(v);
assert.deepEqual(o.comparisons.uniqueCompatibleResponsesByArm,[[8],[5]]);
assert.equal(o.comparisons.originalOSIntervalContains1,true);
assert.equal(o.comparisons.originalPFSIntervalContains1,true);
assert.ok(o.comparisons.responseFisherTwoSidedP>0.05);
assert.equal(o.endpointMatching.sameSecondEndpointTerm,false);
assert.equal(o.authorMetaRole.combinedAnalyzedIfAddedAcrossDistinctTrials,493);
assert.equal(o.authorMetaRole.underlyingRandomizedIfAddedAcrossDistinctTrials,494);
const serialized=JSON.stringify(o,null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(serialized,readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(serialized);
