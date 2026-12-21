"use strict";
const fs = require("node:fs"), path = require("node:path");
const d = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const tab = d.chang2016.table4;
const normalized = tab.rows.map(({id,thousandths:x})=>({id,x:x.map(y=>BigInt(x[3]>=0?y:-y))}));
const pick = id => normalized.find(row=>row.id===id).x;
const sign = i=>i%2===0?1n:-1n, abs=x=>x<0n?-x:x;
const gcd = (a,b)=>b===0n?abs(a):gcd(b,a%b);
const dot = (a,b)=>a.reduce((t,x,i)=>t+x*b[i],0n);
function det(rows) {
  const [a,b,c]=rows;
  return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
const chosen=tab.certificateRows.map(pick);
let lambda=chosen.map((_,i)=>sign(i)*det(chosen.filter((_,j)=>j!==i)));
const divisor=lambda.reduce(gcd,0n);
if(divisor===0n) throw Error("certificate rows have insufficient rank");
lambda=lambda.map(a=>a/divisor);
const zero=[0,1,2].map(j=>dot(lambda,chosen.map(a=>a[j])));
if(zero.some(s=>s!==0n)) throw Error("certificate matrix cancellation failed");
const residual=abs(dot(lambda,chosen.map(a=>a[3]))), weight=lambda.reduce((s,x)=>s+abs(x),0n);
const edge=pick(tab.weightBoundRow), lowest=edge.slice(0,3).reduce((a,b)=>a<b?a:b);
const hiNum=2n*edge[3]+1n, hiDen=2n*lowest-1n, scale=10n**BigInt(tab.decimalPlaces);
const deltaNum=hiNum+hiDen, deltaDen=2n*hiDen*scale;
const resDen=weight*scale;
const gt = residual*deltaDen > deltaNum*resDen;
function decimal(n,k){return Number(n)/Number(k);}
const bounds=(r)=>{const x=Number(r)*1000; return [Math.round(2*x)-10,Math.round(2*x)+10].map(y=>y/2000);};
const [A,B,C,D]=d.chen2023.resultsNarrative;
const BR=bounds(B.beta), DR=bounds(D.beta);
const positives={};
for (const [key,re] of Object.entries({caregiverBurden:/^burden-/,depression:/^depression$/,anxiety:/^anxiety$/,qualityOfLife:/^qol-/})) {
  const values=tab.rows.filter(x=>re.test(x.id)).flatMap(x=>x.thousandths);
  positives[key]=[Math.min(...values)/1000,Math.max(...values)/1000];
}
const nitems=d.chang2016.itemsByDomain.reduce((a,b)=>a+b,0);
const s=d.chen2023;
console.log(JSON.stringify({
  chang2016:{
    certificateRows:tab.certificateRows,cofactorVectorSimplified:lambda.map(Number),domainLinearCombinations:zero.map(Number),
    normalizedTotalResidual:{numerator:Number(residual),denominator:Number(resDen),value:decimal(residual,resDen)},
    sumOfWeightsUpper:{numerator:Number(hiNum),denominator:Number(hiDen),value:decimal(hiNum,hiDen)},
    roundingErrorUpper:{numerator:Number(deltaNum),denominator:Number(deltaDen),value:decimal(deltaNum,deltaDen)},
    excess:decimal(residual,resDen)-decimal(deltaNum,deltaDen),
    excludesSharedAdditivePearsonWithinRounding:gt,
    resultsNarrativeRanges:positives,
    resultsNarrativeRangesClose:Object.keys(positives).every(k=>String(positives[k])===String(d.chang2016.printedRanges[k]))
  },
  chen2023:{
    directAnxiety:{B:BR,D:DR,gap:Number((BR[0]-DR[1]).toFixed(3)),canBothPrintOneValue:BR[0]<=DR[1]},
    depressionPrintMatches:A.beta===C.beta&&A.p===C.p,
    analyzedReconstructed:s.invited-s.incomplete,
    responsePercent:100*s.analyzed/s.invited,
    affiliateStigmaScaleRangeReconstructed:[nitems*s.itemMin,nitems*s.itemMax]
  }
},null,2));
