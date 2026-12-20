"use strict";
const I = require("./published-aggregates.json");
const close=(u,v,e=.0005)=>Math.abs(u-v)<=e+1e-12;
const labs=["NC","SCD","MCI"];
function matrix(r,p,n){
  const [m,acc,sp,se]=r, tp=Math.round(se*p), tn=Math.round(sp*n);
  if ([close(tp/p,se),close(tn/n,sp),close((tp+tn)/(p+n),acc)].every(Boolean)) return [m,tp,p-tp,n-tn,tn];
  return null;
}
function replay(rows,task){
  const [p,n]=task.split("/").map(k=>I.analysis_counts[k]);
  const [pr,nr]=task.split("/").map(k=>I.recruitment_counts[k]);
  const candidates=[];
  for(let a=1;a<=111;a++) for(let b=1;b<=111;b++) if(rows.every(r=>matrix(r,a,b))) candidates.push([a,b]);
  if(candidates.length!==1) throw Error("Unexpected common denominators");
  const [a,b]=candidates[0];
  return {common_candidates:candidates, named_retained:[p,n],fits_named_retained:rows.filter(r=>matrix(r,p,n)).length,named_recruited:[pr,nr],fits_named_recruited:rows.filter(r=>matrix(r,pr,nr)).length,recovered_order:["model","TP","FN","FP","TN"],recovered:rows.map(r=>matrix(r,a,b))};
}
function anova(obj){
  const ns=labs.map(k=>I.recruitment_counts[k]), N=ns.reduce((r,x)=>r+x,0), e=.005;
  const [within,withinLo,withinHi]=[0,-1,1].map(q=>obj.moments.reduce((r,[_,s],i)=>r+(ns[i]-1)*(s+q*e)**2,0));
  const between=[0,0,0];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
    const d=Math.abs(obj.moments[i][0]-obj.moments[j][0]), w=ns[i]*ns[j]/N;
    between[0]+=w*d*d;between[1]+=w*Math.max(0,d-2*e)**2;between[2]+=w*(d+2*e)**2;
  }
  const f=(b,w)=>b*(N-3)/(2*w), sf=x=>(1+2*x/(N-3))**(-(N-3)/2);
  const point=f(between[0],within), low=f(between[1],withinHi), high=f(between[2],withinLo);
  return {point,tail:sf(point),rounding_envelope_F:[low,high],rounding_envelope_P:[sf(high),sf(low)],printed_F:obj.printed_F,printed_P:obj.printed_P,printed_F_has_overlap:low<=obj.printed_F+.005&&high>=obj.printed_F-.005};
}
const tables=Object.fromEntries(Object.entries(I.tables).map(([k,ts])=>[k,Object.fromEntries(Object.entries(ts).map(([lab,rows])=>[lab,replay(rows,lab)]))]));
const baseline=Object.fromEntries(Object.entries(I.baseline).map(([k,obj])=>[k,anova(obj)]));
console.log(JSON.stringify({tables,baseline},null,2));
