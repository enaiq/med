import {readFileSync} from 'node:fs';
const d=JSON.parse(readFileSync(new URL('inputs.json',import.meta.url)));
const missing=d.n.map((n,i)=>i===1?0:Array.from({length:n+1},(_,j)=>j).find(j=>Math.abs(j/n*100-d.printed[i])<.05));
missing[1]=d.noncomplete-missing.reduce((a,b)=>a+b,0);
const stays=d.n.map((n,i)=>n-missing[i]), N=stays.reduce((a,b)=>a+b,0);
const M=stays.reduce((p,n,i)=>p+n*d.means[i],0)/N;
const SE=Math.sqrt(stays.reduce((p,n,i)=>p+(n-1)*d.sd[i]**2+n*(d.means[i]-M)**2,0)/(N-1));
const fmt=([[B,S],[L,U],[R,V]])=>({meanB:[B-.05,B+.05],meanSum:[L+R-.1,L+R+.1],sdSumLower:Math.max(0,Math.abs(U-V)-.1),sdBUpper:S+.05});
console.log(JSON.stringify({missing,stays,N,M,pooledSD:SE,adjacentAcc:[290/N,291/N],mriOver:fmt(d.mriOver),mriOther:fmt(d.mriAtOrUnder)},null,2));
