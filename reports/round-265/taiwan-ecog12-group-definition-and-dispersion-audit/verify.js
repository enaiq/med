"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const g=x.table1.ecog, h=.5*10**(-x.table1.printingPlaces);
const total=g.reduce((p,a)=>p+a.n,0),dfB=g.length-1,dfW=total-g.length;
const rd=(z,d=8)=>Number(z.toFixed(d));
function bss(displacement) {
  let b=0;
  for(let i=0;i<g.length;i++) for(let j=i+1;j<g.length;j++){
    const d=Math.max(0,Math.abs(g[i].m-g[j].m)+displacement);
    b+=g[i].n*g[j].n*d*d/total;
  }
  return b;
}
function wss(displacement,sem=false) {
  return g.reduce((p,a)=>p+(a.n-1)*(a.dispersion+displacement)**2*(sem?a.n:1),0);
}
const F=(b,w)=>(b/dfB)/(w/dfW), c=x.sameScoreConditional;
console.log(JSON.stringify({
  cohortPositiveControl:{sum:total,retentionPercent:rd(100*x.publishedFlow.completed/x.publishedFlow.consentedEligible)},
  healthGroupScoreConditional:{commonScoreRange:[c.components*c.minimumOnOrdinaryVersion,c.components*c.maxComponentInHAUnderPublishedGroupDefinition],
    tableMeanRounding:[rd(g[0].m-h),rd(g[0].m+h)]},
  anovaIfEachDispersionIsTheGroupSD:{df:[dfB,dfW],printedF:x.table1.f,centerF:rd(F(bss(0),wss(0))),
    conservativeRoundingFRange:[rd(F(bss(-2*h),wss(h))),rd(F(bss(2*h),wss(-h)))]},
  alternativeOrdinarySEMComparisonOnly:{centerF:rd(F(bss(0),wss(0,true))),
    parentheticalDeviationOverDispersion:g.map(a=>[(a.m-a.paren[0])/a.dispersion,(a.paren[1]-a.m)/a.dispersion].map(v=>rd(v)))}
},null,2));
