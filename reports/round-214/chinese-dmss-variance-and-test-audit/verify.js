"use strict";
const fs=require("node:fs");
const path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const r=(v,d=9)=>Number(v.toFixed(d));
const bounds=v=>{
 const n=Number(v),precision=(v.split(".")[1]||"").length,h=.5*10**(-precision);
 return [n-h,n+h];
};
const intervalHit=(v,w)=>Math.max(v[0],w[0])<=Math.min(v[1],w[1]);
function gl(n) {
 const c=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,
 12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
 if(n<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*n))-gl(1-n);
 n-=1;let a=.99999999999980993;for(let i=0;i<c.length;i++)a+=c[i]/(n+i+1);
 const t=n+c.length-.5;return .5*Math.log(2*Math.PI)+(n+.5)*Math.log(t)-t+Math.log(a);
}
function fraction(a,b,z) {
 const th=1e-290;let c=1, d=1-(a+b)*z/(a+1);
 if(Math.abs(d)<th)d=th; d=1/d;let h=d;
 for(let k=1;k<=400;k++){
  let kk=2*k,t=k*(b-k)*z/((a+kk-1)*(a+kk));
  d=1+t*d;if(Math.abs(d)<th)d=th; c=1+t/c;if(Math.abs(c)<th)c=th; d=1/d;h*=d*c;
  t=-(a+k)*(a+b+k)*z/((a+kk)*(a+kk+1));
  d=1+t*d;if(Math.abs(d)<th)d=th; c=1+t/c;if(Math.abs(c)<th)c=th; d=1/d;
  const n=d*c;h*=n;if(Math.abs(n-1)<1e-13)return h;
 }
 throw Error("beta fraction failed");
}
function pt2(t,v) {
 const a=v/2,b=.5,z=v/(v+t*t);
 const bt=Math.exp(gl(a+b)-gl(a)-gl(b)+a*Math.log(z)+b*Math.log1p(-z));
 return z<(a+1)/(a+b+2)?bt*fraction(a,b,z)/a:1-bt*fraction(b,a,1-z)/b;
}
const n=x.cn.groupSizes,dfp=n.reduce((s,g)=>s+g,0)-2;
const cnResults=x.cn.subgroups.map(d=>{
 const m=d.m.map(Number),s=d.s.map(Number),varTerms=s.map((z,i)=>z*z/n[i]);
 const diff=Math.abs(m[0]-m[1]);
 const vw=varTerms[0]+varTerms[1];
 const mse=((n[0]-1)*s[0]**2+(n[1]-1)*s[1]**2)/dfp;
 const dfw=vw**2/(varTerms[0]**2/(n[0]-1)+varTerms[1]**2/(n[1]-1));
 const tw=diff/Math.sqrt(vw), tp=diff/Math.sqrt(mse*(1/n[0]+1/n[1]));
 const deltaHalf=d.m.reduce((acc,v)=>acc+(Number(v)-bounds(v)[0]),0);
 const sl=d.s.map(v=>bounds(v)[0]),sh=d.s.map(v=>bounds(v)[1]);
 const vl=sl.map((s,i)=>s*s/n[i]),vh=sh.map((s,i)=>s*s/n[i]);
 const sum=v=>v[0]+v[1], bottom=v=>v[0]**2/(n[0]-1)+v[1]**2/(n[1]-1);
 const twb=[(diff-deltaHalf)/Math.sqrt(sum(vh)),(diff+deltaHalf)/Math.sqrt(sum(vl))];
 const dwb=[sum(vl)**2/bottom(vh),sum(vh)**2/bottom(vl)];
 const pooledSe=v=>Math.sqrt(((n[0]-1)*v[0]**2+(n[1]-1)*v[1]**2)/dfp*(1/n[0]+1/n[1]));
 const tpb=[(diff-deltaHalf)/pooledSe(sh),(diff+deltaHalf)/pooledSe(sl)];
 const welchP=[pt2(twb[1],dwb[1]),pt2(twb[0],dwb[0])];
 const pooledP=[pt2(tpb[1],dfp),pt2(tpb[0],dfp)];
 return {name:d.name,printedAbsT:Number(d.stat),stars:d.stars,
   welch:{unroundedEstimate:r(tw),df:r(dfw),pTwoSided:r(pt2(tw,dfw)),roundingEnvelopeT:twb.map(v=>r(v)),roundingEnvelopeDf:dwb.map(v=>r(v)),
     conservativeTwoSidedP:welchP.map(v=>r(v)),compatibleWithPrintedT:intervalHit(bounds(d.stat),twb)},
   pooled:{unroundedEstimate:r(tp),df:dfp,pTwoSided:r(pt2(tp,dfp)),roundingEnvelopeT:tpb.map(v=>r(v)),
     conservativeTwoSidedP:pooledP.map(v=>r(v)),compatibleWithPrintedT:intervalHit(bounds(d.stat),tpb)}};
});
const h=x.hk,v=h.variancePercent,vRows=v.tableRows.map(Number),vr=v.tableRows.map(bounds);
const sum=vRows.reduce((acc,z)=>acc+z,0), envelope=[0,1].map(i=>vr.reduce((acc,z)=>acc+z[i],0));
const aRange=bounds(v.abstract);
const k=h.relevancePanelProfessionals+h.relevancePanelCaregivers;
const iFloor=bounds(h.content.printedItemRange[0])[0];
const u=Array.from({length:k+1},(_,i)=>i/k).filter(v=>v>=iFloor);
const minimumDf=h.retainedItems*(h.retainedItems-1)/2;
const initialDf=h.phaseIItems*(h.phaseIItems-1)/2;
const cdfBound=Math.exp(bounds(h.bartlett.printedStatistic)[1]/2-minimumDf*Math.log(2)/2);
const o={hk:{
   bartlettP:bounds(h.bartlett.printedP).map(v=>r(v)),publishedAlpha:h.studyAlphaThreshold,
   conditionalOrdinaryChiSquare:{conditionalMinimumDf:minimumDf,initialDf,lowerTailUpperBound:cdfBound},
   variance:{tableSum:r(sum),tableFullRounding:envelope.map(v=>r(v)),abstractPrintedRange:aRange.map(v=>r(v)),tableMatchesBody:intervalHit(envelope,bounds(v.body))},
   contentValidity:{eligiblePanelSize:k,largestNonUnanimousProportion:(k-1)/k,printedItemLowerBound:iFloor,allowableItemProportions:u,
      candidateScaleStatistics:u,printedScaleWindow:bounds(h.content.printedScale).map(v=>r(v))}
 },cnResults};
const act=cnResults[0];
if(bounds(h.bartlett.printedP)[0]<=h.studyAlphaThreshold||intervalHit(envelope,aRange)||!o.hk.variance.tableMatchesBody||
   u.length!==1||u[0]!==1||bounds(h.content.printedScale)[1]>=1||
   !act.welch.compatibleWithPrintedT||act.welch.conservativeTwoSidedP[0]<=.01||
   act.pooled.compatibleWithPrintedT||act.pooled.conservativeTwoSidedP[1]>=.01||
   !cnResults[1].welch.compatibleWithPrintedT||!cnResults[2].pooled.compatibleWithPrintedT)throw Error("Audit guard failed");
console.log(JSON.stringify(o,null,2));
