"use strict";
const fs=require("node:fs"),path=require("node:path");
const X=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const n=X.group_headers.map(q=>q.n), N=n.reduce((u,v)=>u+v,0), df1=n.length-1, df2=N-n.length;
if(df1!==2)throw Error("special F tail used only for numerator df=2");
const p=(F)=>Math.exp(-df2/2*Math.log1p(2*F/df2));
const rows=X.rows.map(r=>{
 const b=[0,0,0],w=[0,0,0],h=.005;
 // Pairwise identity for between-groups sums. Each printed mean permits half a last place.
 for(let i=0;i<n.length;i++){
   for(let j=i+1;j<n.length;j++){
     const d=Math.abs(r.mean[i]-r.mean[j]);
     for(let k=-1;k<=1;k++)b[k+1]+=n[i]*n[j]*Math.max(0,d+k*2*h)**2/N;
   }
   for(let k=-1;k<=1;k++)w[k+1]+=(n[i]-1)*(r.sd[i]+k*h)**2;
 }
 const fAtSummaries=(b[1]/df1)/(w[1]/df2);
 const rangeF=[(b[0]/df1)/(w[2]/df2),(b[2]/df1)/(w[0]/df2)];
 const f0=Number(r.f), printF=[f0-.0005,f0+.0005];
 const rangeP=[p(printF[1]),p(printF[0])];
 return {
   role:r.role,printed_f:f0,printed_p:r.p,fAtSummaries,rangeF,
   ranges_overlap:Math.max(rangeF[0],printF[0])<=Math.min(rangeF[1],printF[1]),
   p_for_printed_f:p(f0),p_range_from_printed_f:rangeP,
   compatible_with_p_less_than_point001:rangeP[0]<.001
 };
});
console.log(JSON.stringify({group_n:n,n:N,df:[df1,df2],rows},null,2));
