"use strict";
// Offline: node verify.js | diff - results.json
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const rnd=y=>Number(y.toFixed(10));
function integral(f,a,b){const n=20000,h=(b-a)/n;let s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);return h*s/3;}
function p(r,d){const T=Math.abs(r)*Math.sqrt(d/(1-r*r)),f=a=>Math.max(0,Math.cos(a))**(d-1);return integral(f,Math.atan(T/Math.sqrt(d)),Math.PI/2)/integral(f,0,Math.PI/2);}
const pp=x.table4.rows.map(([group,outcome,n,pr,printedP])=>{
 const r=Number(pr),d=n-x.table4.covariateCount-2;
 const P=p(r,d),lo=p(r+.0005,d),hi=p(r-.0005,d),v=Number(printedP);
 return {group,outcome,n,df:d,printedR:r,printedP,twoSidedFromCenter:rnd(P),pWindow:[rnd(lo),rnd(hi)],tablePIsCompatible:hi>=Math.max(0,v-.0005)&&lo<=v+.0005};
});
function possible(s,n){
 const v=Number(s),k=s.includes(".")?10**s.split(".")[1].length:1;
 const a=Math.round(v*k),z=[];
 for(let j=0;j<=n;j++)if((2*a-1)*n<=2*k*100*j&&2*k*100*j<(2*a+1)*n)z.push(j);
 return z;
}
const n1=x.cohort.nRiskMCI,n0=x.cohort.nNC;
const rows=x.table5RiskMciVersusNC.map(([threshold,S,P])=>({threshold,printedSensitivity:S,printedSpecificity:P,numeratorWhenUsingNCAsSensitivity:possible(S,n0),numeratorWhenUsingRiskMCIAsSpecificity:possible(P,n1),numeratorWhenUsingRiskMCIAsSensitivity:possible(S,n1),numeratorWhenUsingNCAsSpecificity:possible(P,n0)}));
function allDens(max,c){return Array.from({length:max},(_,i)=>i+1).filter(n=>x.table5RiskMciVersusNC.every(r=>possible(r[c],n).length>0));}
console.log(JSON.stringify({
 abstractAndBody:{thresholdCorrespondence:x.cutoffDisplays,raterReliability:x.raterReliability},
 table4:{commonCondition:"ordinary two-sided partial correlation, two controls, printed group n as effective n",allTablePWindowsCompatible:pp.every(r=>r.tablePIsCompatible),rows:pp,bodyPDementiaMoCA:x.table4.acceptedResultsDementiaMoCAP},
 table5:{sensitivityColumnSharedCandidateDenominatorsUpTo37:allDens(n0,1),specificityColumnSharedCandidateDenominatorsUpTo37:allDens(n0,2),rows}
},null,2));
