// Aggregate publication checks; run node verify.mjs.
const a=35,b=9,c=26,d=12;
const nf=a+b,nm=c+d,nt=nf+nm,ki=a+c,ko=b+d;
function C(n,k){if(k<0||k>n)return 0n;let out=1n;for(let i=1;i<=k;i++)out=out*BigInt(n+1-i)/BigInt(i);return out;}
const w=(k)=>C(ki,k)*C(ko,nf-k);
let two=0n,upper=0n,lower=0n,norm=0n;
const wObserved=w(a);
for(let k=Math.max(0,nf-ko);k<=Math.min(ki,nf);k++){const q=w(k);norm+=q;if(q<=wObserved)two+=q;if(k>=a) upper+=q;if(k<=a) lower+=q;}
if(norm!==C(nt,nf)) throw new Error("fixed-margin normalizer");
const chi=nt*(a*d-b*c)**2/(nf*nm*ki*ko);
const g=x=>Math.exp(-x*x/2);
function integrate(f,x,y,k=16384){
 const h=(y-x)/k;let s=f(x)+f(y);
 for(let j=1;j<k;j++)s+=(j%2?4:2)*f(x+j*h);
 return s*h/3;
}
const rows=[
 {label:"whole_body",n:82,mean:10.11,SD:17.73,precision:2,range:[1,29]},
 {label:"whole_table",n:82,mean:10.1,SD:17.7,precision:1,range:[1,29]},
 {label:"female_table",n:44,mean:10.7,SD:17.5,precision:1,range:[1,29]},
 {label:"male_table",n:38,mean:9.1,SD:15.6,precision:1,range:[1,20]}
];
const duration=rows.map(row=>{
 const [lo,hi]=row.range,wExact=hi-lo,wRounded=hi-lo+1;
 return {...row,ordinarySampleSDUpperExact:wExact/2*Math.sqrt(row.n/(row.n-1)),
 ordinarySampleSDUpperWithRoundedEndpoints:wRounded/2*Math.sqrt(row.n/(row.n-1)),
 ordinarySampleSDUpperWithRoundedEndpointsForAnyNAtLeastTwo:wRounded/Math.sqrt(2),
 printedSDLower:row.SD-.5*10**(-row.precision)};
});
const strata=[39,36,7];
console.log(JSON.stringify({cohort:{currentAge:[18,89],onsetAge:[1,78],distributionCounts:strata,distributionTotal:strata.reduce((x,y)=>x+y,0),distributionPercents:strata.map(v=>Number((100*v/nt).toFixed(1)))},idiopathic:{
 counts:[[a,b],[c,d]],printedPercentages:[79.6,68.4],narrativePUpper:.005,
 pearsonChi2:chi,pearsonTwoSidedP:integrate(g,Math.sqrt(chi),12)/integrate(g,0,12),fixedMarginFisherProbabilityOrderedTwoSided:Number(two)/Number(norm),higherFemaleOneSidedP:Number(upper)/Number(norm),otherOneSidedP:Number(lower)/Number(norm)
},durationRows:duration,abstractDuration:{mean:6.01,SD:3.73,range:[1,29]},printedAgeClockDifference:Number((53.45-43.34).toFixed(2))},null,2));
