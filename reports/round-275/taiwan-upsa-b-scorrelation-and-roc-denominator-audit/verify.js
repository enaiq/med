"use strict";
const fs=require("node:fs");
const path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf-8"));
function integral(fun,a,b,N=4096){
  const step=(b-a)/N;let total=fun(a)+fun(b);
  for(let i=1;i<N;i++) total+=(i%2?4:2)*fun(a+i*step);
  return total*step/3;
}
// Absolute t conventional approximation; substitute t = sqrt(df) tan(theta).
function pTwoSided(r,n){
  const df=n-2, x=Math.abs(r);
  const t=x*Math.sqrt(df/(1-x*x));
  const theta=Math.atan(t/Math.sqrt(df));
  const upper=Math.PI/2, f=u=>Math.cos(u)**(df-1);
  return integral(f,theta,upper)/integral(f,0,upper);
}
const n=I.cohort.patients_schizophrenia, half=0.5*10**(-I.published_decimal_precision.coefficient), phalf=0.5*10**(-I.published_decimal_precision.p);
const rows=I.correlations.map(c=>{
  const x=Math.abs(c.r), range=[pTwoSided(x+half,n),pTwoSided(x-half,n)], sign=c.p.startsWith("<"),
    pNumber=Number(c.p.replace("<",""));
  const compatible=sign?range[0]<pNumber:range[0]<=pNumber+phalf&&range[1]>=pNumber-phalf;
  return {...c, conventionalPNominal:pTwoSided(x,n), conventionalPRange_atTableN:range, compatible};
});
const primary=rows.find(q=>q.upsa_b_subscale==="communication"&&q.scors_rater==="subject");
const conditionalMin=Math.min(...Array.from({length:n-2},(_,i)=>pTwoSided(Math.abs(primary.r)+half,i+3)));
const pairRows=["subject","interviewer","global"].map(k=>I.scors_roc_percent[k]);
function candidates(x,n){
 const f=10**I.published_decimal_precision.roc_percent, d=Math.round(x*f), ks=[];
 for(let k=0;k<=n;k++) if(2*Math.abs(k*f*100-n*d)<=n)ks.push(k);
 return ks;
}
const paired=[n,I.cohort.matched_healthy_controls];
const across=paired.map((nn,col)=>Array.from({length:nn},(_,i)=>i+1).filter(k=>pairRows.every(r=>candidates(r[col],k).length)));
const hit68=pairRows.map(row=>row.map((x,j)=>candidates(x,paired[j])));
const hit67=pairRows.map(row=>row.map(x=>candidates(x,67)));
const tests={minimumConventionalPAbovePrintedWindow:conditionalMin>Number(primary.p)+phalf, otherCorrelationsCompatible:rows.filter(q=>q.compatible).length===5, rocSixEmptyAt68:hit68.flat().every(x=>x.length===0), rocBothCommonAt67:across.every(x=>x.length===1&&x[0]===67)};
if(!Object.values(tests).every(Boolean)) throw Error(JSON.stringify(tests));
console.log(JSON.stringify({table2CommunicationSubject:primary, minConventionalPForN3to68:conditionalMin, table2Rows:rows,
  scorsRocOtherTool:{publishedRates:pairRows,countCandidatesAt68:hit68,countCandidatesAt67:hit67,commonSampleSizesByRateColumnUpto68:across}, tests},null,2));
