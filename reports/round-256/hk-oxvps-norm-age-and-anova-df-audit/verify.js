"use strict";
// Offline: node verify.js | diff - results.json
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const m=x.models,c=x.cohort,d=m.completeCases-m.covariates-m.intercept;
function bin(n,k){let r=1;for(let i=1;i<=k;i++)r=r*(n-k+i)/i;return r;}
function tail10(f){const p=44/(44+10*f);let r=0;for(let k=22;k<=26;k++)r+=bin(26,k)*p**k*(1-p)**(26-k);return r;}
function integrate(f,l,r){const n=12000,h=(r-l)/n;let s=f(l)+f(r);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(l+i*h);return h*s/3;}
function tail1(f){const g=u=>Math.max(0,Math.cos(u))**(d-1);return integrate(g,Math.atan(Math.sqrt(f/d)),Math.PI/2)/integrate(g,0,Math.PI/2);}
function range(v){const n=Number(v),h=0.5*10**(-(v.split(".")[1]||"").length);return [n-h,n+h];}
function rr(v){return Number(v.toPrecision(10));}
function cmp(fun,f,p){
  const z=range(f), a=p[0]==="<"?[0,Number(p.slice(1))]:range(p);
  if(z[0]<0)z[0]=0;
  const r=[fun(z[1]),fun(z[0])];
  return {tailAtDisplayedF:rr(fun(Number(f))),tailRangeFromFRounding:r.map(rr),compatible:r[0]<=a[1]&&a[0]<=r[1]};
}
const rows=x.table5.map(([id,F,P])=>({id,F,P,printedDf:cmp(tail10,F,P),singleResponseDf:cmp(tail1,F,P)}));
console.log(JSON.stringify({cohort:{publishedRanges:[c.abstractAgeYears,c.resultsAgeYears],under45:c.table1AgeCounts[0],sumAgeBands:c.table1AgeCounts.reduce((a,b)=>a+b),recruitedMinusExcluded:c.recruited-c.excluded},table5:{printedDf:m.table5HeaderDf,conditionalSingleResponseDf:[1,d],matchesUsingPrintedDf:rows.filter(z=>z.printedDf.compatible).length,matchesUsingSingleResponseDf:rows.filter(z=>z.singleResponseDf.compatible).length,rows}},null,2));
