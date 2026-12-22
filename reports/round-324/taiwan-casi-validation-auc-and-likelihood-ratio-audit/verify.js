"use strict";
const {readFileSync}=require("node:fs"), {join}=require("node:path");
const x = JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const round=(x,k=10)=>Number(x.toFixed(k));
function interval(s){
  const q=Number(s), d=10 ** -(s.split(".")[1] || "").length / 2;
  return [q-d,q+d];
}
function overlap(x,y){return Math.max(x[0],y[0]) <= Math.min(x[1],y[1]);}
const lik=x.table3.map(r=>{
  const [a,b]=interval(r.se), [c,d]=interval(r.sp);
  const plus=[a/(1-c),b/(1-d)], minus=[(1-b)/d,(1-a)/c];
  const out={model:r.name,LRplusRange:plus.map(v=>round(v)),LRminusRange:minus.map(v=>round(v)),printedLRplus:r.lrPos,printedLRminus:r.lrNeg,LRplusWindowOverlaps:overlap(plus,interval(r.lrPos)),LRminusWindowOverlaps:overlap(minus,interval(r.lrNeg))};
  if(r.mathematicalControl){
    const [se,sp]=r.mathematicalControl;
    const p=se/(1-sp), n=(1-se)/sp;
    out.control={se,sp,LRplus:round(p),LRminus:round(n),displayMatches:se.toFixed(2)===Number(r.se).toFixed(2)&&sp.toFixed(2)===Number(r.sp).toFixed(2)&&p.toFixed(2)===Number(r.lrPos).toFixed(2)&&n.toFixed(2)===Number(r.lrNeg).toFixed(2)};
  }
  return out;
});
const auc=x.aucs.map(r=>({model:r.model,upperTextEqual:r.section34.upper===r.table3.upper,upperMatchesIfTable3ValueReadAsPercent:Number(r.section34.upper)===Number(r.table3.upper)/100}));
const c=x.cohortTotals;
console.log(JSON.stringify({splitTotal:c.derivation+c.validation,derivationRatePct:round(100*c.casiStudyOutcomeDerivation/c.derivation),validationRatePct:round(100*c.casiStudyOutcomeValidation/c.validation),auc,likelihoodRatios:lik},null,2));
