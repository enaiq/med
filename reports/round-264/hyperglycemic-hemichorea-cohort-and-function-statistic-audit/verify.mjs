// Ordinary aggregate t-tests; all inputs from the formal publication. Run node verify.mjs.
const nA=20,nB=24,dfMax=nA+nB-2;
function integrate(f,a,b,N=16384){
 const h=(b-a)/N;let u=f(a)+f(b);
 for(let j=1;j<N;j++)u+=(j%2?4:2)*f(a+h*j);
 return u*h/3;
}
function student2(t,df){
 const f=q=>Math.cos(q)**(df-1);
 return integrate(f,Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2)/integrate(f,0,Math.PI/2);
}
const pub={means:[57.25,52.58],SDs:[3.32,5.17],printedT:-3.481,printedPStrictUpper:.001};
const tAbsHigh=Math.abs(pub.printedT)+.0005;
function pooledT(x,y,s,r){
 return (y-x)/Math.sqrt(((nA-1)*s*s+(nB-1)*r*r)/dfMax*(1/nA+1/nB));
}
function welch(x,y,s,r){
 const a=s*s/nA,b=r*r/nB;
 return {t:(y-x)/Math.sqrt(a+b),df:(a+b)**2/(a*a/(nA-1)+b*b/(nB-1))};
}
const pooled=pooledT(...pub.means,...pub.SDs),w=welch(...pub.means,...pub.SDs);
const [x,y]=pub.means,[s,r]=pub.SDs,h=.005;
const pooledTAbsRange=[Math.abs(pooledT(x-h,y+h,s+h,r+h)),Math.abs(pooledT(x+h,y-h,s-h,r-h))];
const welchTAbsRange=[Math.abs(welch(x-h,y+h,s+h,r+h).t),Math.abs(welch(x+h,y-h,s-h,r-h).t)];
const controls=[["upper_at_admission",-.761,.451],["lower_at_admission",-.540,.592],["lower_at_discharge",-3.005,.004],["lower_change",-2.513,.016]].map(([name,t,p])=>{
 const p2=student2(t,dfMax);return {name,t,printedP:p,ordinaryPusingPrintedTdf42:p2,roundedMatches:Number(p2.toFixed(3))===p};
});
console.log(JSON.stringify({
 cohort:{allHemichoreaHemiballism:44,abstractChineseLabelledHCNH:44,HCNH:20,strokeRelated:24,sum:20+24},
 dischargeUpperLimb:{pub,groupNs:[nA,nB],independentTwoSampleDfUpper:dfMax,maxPrintedAbsTWithRounding:tAbsHigh,
 ordinaryTwoSidedPLowerFromPrintedT:student2(tAbsHigh,dfMax),
 pooled:{t:pooled,df:dfMax,p:student2(pooled,dfMax),absTRoundingRange:pooledTAbsRange},
 welch:{...w,p:student2(w.t,w.df),absTRoundingRange:welchTAbsRange}},
 controls
},null,2));
