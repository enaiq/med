"use strict";
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const x = JSON.parse(readFileSync(join(__dirname, "inputs.json"), "utf8"));
function dt1(q) {
  const z = Math.sqrt(q / 2), n = 1024, h = z/n;
  let sum = 1 + Math.exp(-z*z);
  for(let k=1;k<n;k++) sum += (k%2===0?2:4)*Math.exp(-((k*h)**2));
  return 1-(2/Math.sqrt(Math.PI))*h*sum/3;
}
function precision(s){return (10 ** -(s.split(".")[1]||"").length)/2;}
function clean(x){return Number(x.toFixed(10));}
const comparators=x.printedComparisons.map(({endpoint,tools,chiSquare,p})=>{
  const q=Number(chiSquare), d=precision(chiSquare), p0=Number(p), pd=precision(p);
  const z={endpoint,tools,printedChiSquare:chiSquare,printedP:p,hasNonnegativeChiSquareValue:q+d>=0};
  if(q>=0){
    const lo=dt1(q+d), hi=dt1(Math.max(0,q-d));
    Object.assign(z,{referenceDegreesOfFreedom:1,upperTailAtCenter:clean(dt1(q)),upperTailAcrossPrintedChiSquareWindow:[clean(lo),clean(hi)],pRoundingCompatible:hi>=p0-pd&&lo<=p0+pd});
  }
  return z;
});
console.log(JSON.stringify({sampleTotal:x.aggregate.normalCognition+x.aggregate.mildCognitiveImpairment+x.aggregate.dementia,comparators},null,2));
