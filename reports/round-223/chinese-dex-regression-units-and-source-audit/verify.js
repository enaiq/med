"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function integral(a,b,df){
 const n=16384,h=(b-a)/n,p=v=>Math.cos(v)**(df-1);
 let sum=p(a)+p(b);
 for(let i=1;i<n;i++)sum+=(i%2?4:2)*p(a+i*h);
 return sum*h/3;
}
function tp(t,df){return integral(Math.atan(t/Math.sqrt(df)),Math.PI/2,df)/integral(0,Math.PI/2,df);}
const {illustrativeDf:df,DEXSD:sx}=x.study;
const hw=.005,hs=.05;
const checks=x.regressionDEX.map(z=>{
 const b=z.absBeta,e=z.se,y=z.outcomeSD;
 const same=[(b-hw)/(e+hw),(b+hw)/(e-hw)];
 const mix=[(b-hw)*(y-hs)/((e+hw)*(sx+hs)),(b+hw)*(y+hs)/((e-hw)*(sx-hs))];
 const p=(r)=>[tp(r[1],df),tp(r[0],df)];
 return {outcome:z.outcome,publishedP:z.publishedP,same:{t:same,p:p(same)},mixedUnits:{t:mix,p:p(mix),centerT:b*y/(e*sx),centerP:tp(b*y/(e*sx),df)}};
});
const {bdex:k,other:m,n}=x.study;
const [my,mz]=x.table2Total.groupMeans,[sy,sz]=x.table2Total.groupSDs;
const cMean=(k*my+m*mz)/n;
const cSD=Math.sqrt(((k-1)*sy**2+(m-1)*sz**2+k*m/n*(my-mz)**2)/(n-1));
const pooled={combinedMean:cMean,combinedSD:cSD,prevalencePct:100*k/n};
if(x.table3MarkedStandardError.se>=0||checks[0].same.p[0]<.29||Math.round(1000*checks[0].mixedUnits.centerP)!==2||checks[3].mixedUnits.p[0]<.1)throw Error("main check");
if(Math.round(cMean*10)/10!==x.table2Total.combinedMean||Math.round(cSD*10)/10!==x.table2Total.combinedSD||Math.round(pooled.prevalencePct*10)/10!==x.study.reportedPrevalencePercent)throw Error("positive controls");
console.log(JSON.stringify({illustrativeDf:df,negativePrintedSE:x.table3MarkedStandardError,checks,pooled},null,2));
