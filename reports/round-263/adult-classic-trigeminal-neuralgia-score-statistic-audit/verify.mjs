// Reproduces printed aggregate fields only. Run: node verify.mjs
const n1=34,n2=29, loDf=Math.min(n1-1,n2-1),hiDf=n1+n2-2;
const rows=[
 {metric:"HAMA",mean1:8.56,sd1:6.01,mean2:3.93,sd2:2.92,mean2Decimals:2,tPrint:3.98,pPrint:.001},
 {metric:"HAMD",mean1:10.62,sd1:6.73,mean2:4.6,sd2:2.27,mean2Decimals:1,tPrint:4.88,pPrint:.001}
];
function simpson(f,a,b,N=16384){
 const h=(b-a)/N;
 let s=f(a)+f(b);
 for(let i=1;i<N;i++)s+=(i%2===0?2:4)*f(a+i*h);
 return s*h/3;
}
function twoT(t,df){
 const f=q=>Math.cos(q)**(df-1);
 return simpson(f,Math.atan(Math.abs(t)/Math.sqrt(df)),Math.PI/2)/simpson(f,0,Math.PI/2);
}
function tailChi1(x){
 const g=u=>Math.exp(-u*u/2);
 return simpson(g,Math.sqrt(x),12)/simpson(g,0,12);
}
function ratioBounds(r){
 const h=.005,h2=.5*10**(-r.mean2Decimals);
 const diff=r.mean1-r.mean2;
 const se=(x,y)=>Math.sqrt(x*x/n1+y*y/n2);
 return [(diff-h-h2)/se(r.sd1+h,r.sd2+h),(diff+h+h2)/se(r.sd1-h,r.sd2-h)];
}
const known=rows.map(r=>{
 const a=r.sd1*r.sd1/n1,b=r.sd2*r.sd2/n2, v=a+b;
 const tw=(r.mean1-r.mean2)/Math.sqrt(v);
 const nu=v*v/(a*a/(n1-1)+b*b/(n2-1));
 const tp=(r.mean1-r.mean2)/Math.sqrt(((n1-1)*r.sd1*r.sd1+(n2-1)*r.sd2*r.sd2)/hiDf*(1/n1+1/n2));
 const pRange=[twoT(r.tPrint+.005,hiDf),twoT(r.tPrint-.005,loDf)];
 const welchTFromRoundedSummaries=ratioBounds(r);
 return {print:r, pRangeFromRoundedTAndFullSampleDf:pRange, pPrintRoundingSupport:[.0005,.0015],
  printedPBinDisjoint:pRange[1]<.0005, welchTFromRoundedSummaries,
  welchTRangesAgree:r.tPrint+.005>=welchTFromRoundedSummaries[0] && r.tPrint-.005<=welchTFromRoundedSummaries[1],
  usingPrintedCenters:{welch:{t:tw,df:nu,p:twoT(tw,nu)},pooled:{t:tp,df:hiDf,p:twoT(tp,hiDf)}}};
});
const [a,b,c,d]=[16,18,15,14];
const chi=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
const out={groupNs:[n1,n2], ordinaryDegreesOfFreedom:[loDf,hiDf], scoreRows:known, positiveControl:{genderCells:[[a,b],[c,d]],printedChi2:.136,calculatedChi2:chi,printedP:.712,calculatedP:tailChi1(chi)}};
console.log(JSON.stringify(out,null,2));
