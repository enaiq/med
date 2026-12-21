"use strict";
// Offline: node verify.js | diff - results.json
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const rr = z => Number(z.toFixed(9));
const exp3 = z => z.toExponential(3);
const n = x.cohort.n;
const m = x.table2PSI2.meanPrinted.map(Number);
const s = x.table2PSI2.sdPrinted.map(Number);
const tot = n.reduce((a,b) => a+b,0);
const df = tot - n.length;
const d = x.table2PSI2.withinEachMeanOrSdHalfRoundingUnit;
const MSE = shift => n.reduce((a,b,i) => a+(b-1)*(s[i]+shift)**2,0)/df;
function integrate(f,a,b) {
  const steps = 20000;
  const h = (b-a)/steps;
  let w=f(a)+f(b);
  for (let i=1;i<steps;i++) w += (i%2 ? 4 : 2)*f(a+i*h);
  return w*h/3;
}
function pT(t) {
  const f = a => Math.max(0,Math.cos(a))**(df-1);
  return integrate(f,Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2)/integrate(f,0,Math.PI/2);
}
function lookup(i,j) {
  const dm = Math.abs(m[i]-m[j]);
  const c = 1/n[i]+1/n[j];
  const value = dm/Math.sqrt(c*MSE(0));
  const low = pT((dm+2*d)/Math.sqrt(c*MSE(-d)));
  const upper = pT(Math.max(0,dm-2*d)/Math.sqrt(c*MSE(d)));
  const uncorrected = pT(value);
  return {meanDifferenceAbsolute:rr(dm),tFromPrintedValues:rr(value),uncorrectedTwoSidedP:rr(uncorrected),uncorrectedPRangeFromRounding:[rr(low),rr(upper)],threeContrastBonferroniP:rr(Math.min(1,3*uncorrected))};
}
const f = x.table1Sex.femaleCounts;
const femaleTotal = f.reduce((a,b)=>a+b,0);
const pct = i => 100*f[i]/n[i];
const ratio = femaleTotal/tot;
const chi = n.reduce((sum,ni,i)=>{
  const femaleExpected=ni*ratio, otherExpected=ni*(1-ratio);
  return sum+(f[i]-femaleExpected)**2/femaleExpected+(ni-f[i]-otherExpected)**2/otherExpected;
},0);
const weightedMean = n.reduce((a,b,i) => a+b*m[i],0)/tot;
const MSB = n.reduce((a,b,i) => a+b*(m[i]-weightedMean)**2,0)/(n.length-1);
const F = MSB/MSE(0); // The numerator has df=2, so its right tail has a closed form.
const omnibusP = (df/(df+2*F))**(df/2);
console.log(JSON.stringify({
  groupCount:tot,
  table2PSI2: {commonMSE:rr(MSE(0)), residualDf:df, ordinaryOmnibusF:rr(F), omnibusP:exp3(omnibusP), NCvsNegativeMCI:lookup(0,1), NCvsPositiveMCIPositiveControl:lookup(0,2)},
  table1Sex: {femaleTotal, publishedFemalePercentagesRecovered:n.map((_,i)=>pct(i).toFixed(2)), pearsonChiSquare:rr(chi),df:2,ordinaryPearsonRightTailP:rr(Math.exp(-chi/2)), printedP:Number(x.table1Sex.pPrinted)}
},null,2));
