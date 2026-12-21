// Node.js, offline. Published group counts and arithmetic only.
const source={table1:{groupOrder:["BI","CI","UPVD"],n:[20,20,20],
 rows:{HT:[[4,1,5],0.305],SD:[[5,3,5],0.789],OT:[[8,4,12],0.042],HUSVV:[[14,11,15],0.481],
   ipsiversiveOTR:[[5,7,16],0.001],contraversiveOTR:[[9,6,1],0.011]},
 prosePairOT:{printedPearson:6.997,printedP:.042}},
 swiss:{ageRange:[20,88],nByStrokeReference:{stroke:24,peripheral:53},printedForMeasuredSkew:[15,98.2],printedForStroke:[12.5,98.1]}};
function binom(n,k){
 if(k<0||k>n)return 0n;
 k=Math.min(k,n-k);let r=1n;
 for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);
 return r;
}
function pNorm2(a) {
 const n=32768,b=12,h=(b-a)/n,f=x=>Math.exp(-x*x/2);
 let s=f(a)+f(b);
 for(let j=1;j<n;j++)s+=(j%2?4:2)*f(a+j*h);
 return Math.sqrt(2/Math.PI)*h*s/3;
}
const add=x=>x.reduce((a,v)=>a+v,0);
function compare(yes,n) {
 const size=add(n), positive=add(yes), p=positive/size, df=n.length-1;
 const chi=yes.reduce((a,k,j)=>a+(k-n[j]*p)**2/(n[j]*p*(1-p)),0);
 const weight=ks=>ks.reduce((a,k,j)=>a*binom(n[j],k),1n);
 const observed=weight(yes);
 let atMost=0n, all=0n;
 function iterate(previous,remain,j){
  if(j===n.length-1){
   if(remain>=0&&remain<=n[j]){
    const w=weight([...previous,remain]);
    all+=w;if(w<=observed)atMost+=w;
   }
   return;
  }
  for(let k=0;k<=Math.min(n[j],remain);k++)iterate([...previous,k],remain-k,j+1);
 }
 iterate([],positive,0);
 const den=binom(size,positive);
 if(all!==den)throw Error("Fixed-margin enumeration does not close");
 return {positive:yes,n,pearson:chi,df,
   pearsonP:df===1?pNorm2(Math.sqrt(chi)):Math.exp(-chi/2),
   fisherProbabilityOrderingP:Number(atMost)/Number(den)};
}
const sixRows=Object.fromEntries(Object.entries(source.table1.rows).map(([key,[yes,pub]])=>{
 const out=compare(yes,source.table1.n);
 return [key,{...out,printedP:pub,exactMatchesPrint:out.fisherProbabilityOrderingP.toFixed(3)===pub.toFixed(3),
  pearsonMatchesPrint:out.pearsonP.toFixed(3)===pub.toFixed(3)}];
}));
function countCandidates(n,target) {
 return Array.from({length:n+1},(_,k)=>k).filter(k=>(100*k/n).toFixed(1)===target.toFixed(1));
}
const out={source,sixRows,
  allSixExactMatch:Object.values(sixRows).every(v=>v.exactMatchesPrint),
  numberOfPearsonPrintMatches:Object.values(sixRows).filter(v=>v.pearsonMatchesPrint).length,
  prosePairOT:compare([4,12],[20,20]),
  tailIfPrintedStatisticWasOrdinaryPearson:{df1:pNorm2(Math.sqrt(6.997)),df2:Math.exp(-6.997/2)},
  swissStrokeReferenceCandidates:{positiveAmongStroke:countCandidates(24,12.5),negativeAmongPeripheral:countCandidates(53,98.1)}};
if(!out.allSixExactMatch||out.numberOfPearsonPrintMatches!==1)throw Error("Six published p's");
console.log(JSON.stringify(out,null,2));
