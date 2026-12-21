"use strict";
const fs = require("node:fs");
const {join} = require("node:path");
const x = JSON.parse(fs.readFileSync(join(__dirname, "inputs.json"), "utf8"));
const n = x.design.table1, err=.05;
const keys = p => p.split(" / ");
const co = v => 100*v;
const inside = (v, y) => Math.abs(v-y)<err;
function counts(den, pct) {
  const u=Math.round(10*pct); return Array.from({length:den+1},(_,k)=>k).filter(k=>
    2000*k >= (2*u-1)*den && 2000*k <= (2*u+1)*den);
}
const rate=(s,p)=>100*s/p;
const pp=(s,t)=>100*s/(s+100-t);
const nv=(s,t)=>100*t/(t+100-s);
const piP=(s,t,w)=>w*(100-t)/(s*(100-w)+w*(100-t));
const piN=(s,t,w)=>(100-w)*t/(w*(100-s)+(100-w)*t);
function witness(s,t,p,q){
  // Interior search: a single example proves joint compatibility under nearest rounding.
  for(let i=0;i<=100;i++) for(let j=0;j<=100;j++){
    const a=s-.049+.00098*i,b=t-.049+.00098*j;
    const u=pp(a,b),v=nv(a,b);
    if(inside(u,p)&&inside(v,q)) return {sePct:a,spPct:b,ppvPct:u,npvPct:v};
  }
  return null;
}
const dens=(m,pct)=>Array.from({length:m},(_,i)=>i+1).filter(k=>counts(k,pct).length>0);
const checks=x.table6.map(t=>{
  const [a,b]=keys(t.pair), m=n[a],k=n[b];
  const {sensitivityPct:s,specificityPct:z,ppvPct:p,npvPct:q}=t;
  const aSe=counts(m,s), bSp=counts(k,z);
  const pBounds=[piP(s+err,z+err,p-err),piP(s-err,z-err,p+err)];
  const nBounds=[piN(s-err,z-err,q+err),piN(s+err,z+err,q-err)];
  const actual=aSe.length===1&&bSp.length===1
    ? {impliedPpvPct:rate(aSe[0],aSe[0]+k-bSp[0]), impliedNpvPct:rate(bSp[0],bSp[0]+m-aSe[0])} : null;
  const balanced=actual ? {ppvPct:pp(rate(aSe[0],m),rate(bSp[0],k)),npvPct:nv(rate(aSe[0],m),rate(bSp[0],k))}:null;
  return {
    pair:t.pair,thresholdLabel:t.cutoff,listed:[s,z,p,q],
    firstGroupPositive:{groupSizes:[m,k],sensitivityIntegerNumerators:aSe,specificityIntegerNumerators:bSp,empiricalPredictiveValues:actual,balancedPredictiveValuesFromCountCompatibleRates:balanced},
    secondGroupPositive:{groupSizes:[k,m],sensitivityIntegerNumerators:counts(k,s),specificityIntegerNumerators:counts(m,z)},
    anySmallerPairDenominatorForSpecificity:dens(m+k,z),
    balancedFromPrintedCentres:[pp(s,z),nv(s,z)],balancedJointRoundingWitness:witness(s,z,p,q),
    impliedPositiveShareBounds:{fromPpv:pBounds,fromNpv:nBounds},
    firstGroupShare: m/(m+k),secondGroupShare:k/(m+k)
  };
});
const allP=checks.flatMap(z=>[z.impliedPositiveShareBounds.fromPpv,z.impliedPositiveShareBounds.fromNpv]);
const jsafe={
  flow:{printedN:x.design.methodN,summedN:Object.values(n).reduce((u,v)=>u+v,0),adultAgeYears:x.design.ageYears,
    application:{...x.qiu2024,subtractedN:x.qiu2024.screened-x.qiu2024.excludedMCI-x.qiu2024.excludedDementia-x.qiu2024.excludedOther}},
  rocIntegerChecks:{empiricalCompatibilityAssumes:"ordinary unweighted one-person-one-observation, same reference groups, both orientations considered, nearest one-decimal percent with inclusive endpoints",checks,pddGroupPairN:n.NC+n.PDD,pddSpecificity98_9DenominatorsUpToN:dens(x.design.methodN,98.9),pddSpecificity99_6DenominatorsUpToN:dens(x.design.methodN,99.6)},
  predictiveValues:{simultaneousRoundingWitnessAt50PercentRows:checks.filter(z=>z.balancedJointRoundingWitness).length,totalRows:checks.length,necessaryCommonPositiveShareBoundsPercent:[co(Math.max(...allP.map(z=>z[0]))),co(Math.min(...allP.map(z=>z[1])))]},
  pValues:{...x.table5,aboveAbstractUpper:x.table5.publicScales.filter(z=>z.p>x.table5.abstractPUpper).length,belowBodyUpper:x.table5.publicScales.filter(z=>z.p<x.table5.resultsSectionPUpper).length}
};
if(jsafe.flow.printedN!==jsafe.flow.summedN || jsafe.flow.application.subtractedN!==x.qiu2024.final ||
  checks.slice(0,6).some(z=>!z.firstGroupPositive.empiricalPredictiveValues) ||
  checks.slice(-2).some(z=>z.anySmallerPairDenominatorForSpecificity.length) ||
  jsafe.rocIntegerChecks.pddSpecificity99_6DenominatorsUpToN.length ||
  jsafe.predictiveValues.simultaneousRoundingWitnessAt50PercentRows!==9 || jsafe.pValues.aboveAbstractUpper!==3) throw Error("reference or arithmetic check failed");
console.log(JSON.stringify(jsafe,null,2));
