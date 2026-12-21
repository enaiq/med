"use strict";
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const round = (v, d=8) => Number(v.toFixed(d));
const cents = s => Math.round(100 * Number(s));
const sum = a => a.reduce((z,y) => z+y,0);
function normalTwoSided(z) {
  const n=4096, h=z/n, g=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
  let acc=g(0)+g(z);
  for(let j=1;j<n;j++) acc+=(j%2?4:2)*g(j*h);
  return 1-2*acc*h/3;
}
const matched = x.psmRows.flatMap(row=>["beliefs","knowledge"].map(axis=>{
  const v=row[axis], diff=cents(v.treated)-cents(v.control), att=cents(v.att);
  const d=[2*diff-2,2*diff+2], a=[2*att-1,2*att+1];
  return {method:row.name,axis,printedDifference:diff/100,
    differenceRoundingEnvelope:d.map(v=>v/200),reportedATT:att/100,
    jointRoundingPossible:Math.max(d[0],a[0])<Math.min(d[1],a[1]),allUnderlyingDifferencesPositive:d[0]>0};
}));
const tUpperByRounding = round(Number(x.psmRows[3].knowledge.t)+.005,3);
const conditional = {localLinearKnowledgePrintedStars:x.psmRows[3].knowledge.stars,
  localLinearKnowledgeRoundedTUpper:tUpperByRounding, ordinaryTwoSidedPInfimum:round(normalTwoSided(tUpperByRounding)),
  nearestKnowledgePrintedStars:x.psmRows[1].knowledge.stars};
const se = x.labelledSE.map(v=> {
  const n=Number(v.parenthesis), est=Math.abs(Number(v.b));
  return {model:v.model,name:v.name,negativeSignedValueUnderSELabel:n<0,
    ordinaryAbsTUpperIfLiteralSE:n>0?round((est+.0005)/(n-.005)):null};
});
const demographics = x.demographics.map(g=>{
  const n=sum(g.rows.map(v=>v.n));
  return {name:g.name,observedCountSum:n,rows:g.rows.map(v=>{
    const rounded=round(100*v.n/n,2);
    const allD=[];
    for(let d=v.n;d<=x.study.n;d++){
      const expected=cents(v.pct)*d, numerator=v.n*10000*2;
      if (numerator >= 2*expected-d && numerator < 2*expected+d) allD.push(d);
    }
    return {...v,ordinaryShareAtCountSum:rounded,agreesAtCountSum:rounded===Number(v.pct),compatibleDenominatorsWithinFullSample:allD};
  })};
});
const out={matched,conditional,se,demographics};
if(matched.length!==8||matched.some(v=>!v.jointRoundingPossible||!v.allUnderlyingDifferencesPositive)||
   conditional.ordinaryTwoSidedPInfimum<=.05||se.filter(v=>v.negativeSignedValueUnderSELabel).length!==2||
   demographics[0].rows.some(v=>v.agreesAtCountSum)||demographics[0].rows[1].compatibleDenominatorsWithinFullSample.length||
   demographics.slice(1).some(g=>g.rows.some(v=>!v.agreesAtCountSum))) throw Error("Aggregate audit assertion failed");
console.log(JSON.stringify(out,null,2));
