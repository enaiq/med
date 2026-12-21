"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const T=x.table1,ns=x.groupN, k=ns.length, N=x.completed;
const h=.5*10**(-T.meanRoundingPlaces);
const sum=a=>a.reduce((y,z)=>y+z,0), rd=(y,d=8)=>Number(y.toFixed(d));
function interval(center,half){return [rd(center-half),rd(center+half)];}
function overlap(a,b){return Math.max(a[0],b[0])<=Math.min(a[1],b[1]);}
const bySex=[],fromComponents=[];
for(let i=0;i<k;i++){
 const a=x.maleN[i],b=ns[i]-a;
 const p=interval(T.DuCATotal[i],h);
 const m=(a*T.DuCATotalMale[i]+b*T.DuCATotalFemale[i])/ns[i],z=interval(m,h);
 const u=T.part1[i]+T.categorySwitchMean[i]+T.auditoryMemoryRow[i]+T.conditionalPictureMultiplier*T.pictureMemoryRow[i];
 const uBox=interval(u,h*(3+T.conditionalPictureMultiplier));
 bySex.push({group:x.groupOrder[i],maleN:a,femaleN:b,pooledMean:rd(m),reconstructedRange:z,printedRange:p,overlap:overlap(z,p)});
 fromComponents.push({group:x.groupOrder[i],conditionalMean:rd(u),conditionalRange:uBox,printedRange:p,overlap:overlap(uBox,p)});
}
const m=T.categorySwitchMean,s=T.categorySwitchSD;
function classicCenter(dy){let b=0;for(let i=0;i<k;i++)for(let j=0;j<i;j++)b+=ns[i]*ns[j]*(Math.abs(m[i]-m[j])+dy)**2/N;return b/(k-1);}
function classicalF(dy,ds){return classicCenter(dy)/(sum(s.map((z,i)=>(ns[i]-1)*(z+ds)**2))/(N-k));}
function welch(sds){
  const w=sds.map((v,i)=>ns[i]/v**2), W=sum(w), c=sum(w.map((v,i)=>v*m[i]))/W;
  const H=sum(w.map((v,i)=>(1-v/W)**2/(ns[i]-1)));
  const F=sum(w.map((v,i)=>v*(m[i]-c)**2))/(k-1)/(1+2*(k-2)*H/(k*k-1));
  return {F,df:[k-1,(k*k-1)/(3*H)]};
}
const c=welch(s), scale=Math.sqrt(c.F/T.categorySwitchPrintedF), near=s.map(z=>z*scale), w=welch(near);
console.log(JSON.stringify({
 bySex,fromComponentsConditionalOnHalfScale:fromComponents,
 categorySwitchANOVAContrast:{printedF:T.categorySwitchPrintedF,pooledF:rd(classicalF(0,0)),
  pooledFConservativeRange:[rd(classicalF(-2*h,h)),rd(classicalF(2*h,-h))],
  welchCenterF:rd(c.F),welchCenterDf:c.df.map(z=>rd(z)),
  welchWitnessSD:near.map(z=>rd(z)),welchWitnessF:rd(w.F),withinRounding:near.every((z,i)=>Math.abs(z-s[i])<=h)},
 groupClosure:sum(ns),aucPrinted:x.roc
},null,2));
