// Run: node verify.mjs > results.json
// Inputs are published aggregate cells, not reconstructed individual outcomes.
const nHigh=57,nLow=266;
function tail1(x){
 if(x===0)return 1;
 const a=Math.sqrt(x), hi=12, k=4096, h=(hi-a)/k;
 const f=t=>Math.sqrt(2/Math.PI)*Math.exp(-t*t/2);
 let s=f(a)+f(hi);
 for(let i=1;i<k;i++)s+=(i%2?4:2)*f(a+i*h);
 return s*h/3;
}
const d=x=>Number(x.toFixed(10));
const inputs=[
 ["体质量指数分组",27,126,1.779,.182],
 ["性别",31,149,2.056,.152],
 ["年龄分组",18,124,4.309,.038],
 ["子女数分组",34,142,.743,.389],
];
const pearson=inputs.map(([role,a,b,printedChi,printedP])=>{
 const c=nHigh-a,e=nLow-b;
 const chi=(nHigh+nLow)*(a*e-b*c)**2/(nHigh*nLow*(a+b)*(c+e));
 const p=tail1(chi);
 return {role,publishedSelectedCounts:[a,b],denominators:[nHigh,nLow],printedChi,printedP,ordinaryChi1:d(chi),ordinaryP:d(p),
  printedChiTail1:d(tail1(printedChi)),chiAgreesAtDisplayPrecision:Number(chi.toFixed(3))===printedChi,
  pAgreesAtDisplayPrecision:Number(p.toFixed(3))===printedP};
});
const b=-.319,se=.151,W=10.909;
const w=(b/se)**2;
const bounds=[((Math.abs(b)-.0005)/(se+.0005))**2,((Math.abs(b)+.0005)/(se-.0005))**2];
const contrast={b,se,printedWald:W,printedP:"<.001",printedOR:.727,
  ordinaryWald1:d(w),ordinaryWaldP:d(tail1(w)),printedWaldTail1:d(tail1(W)),WaldRoundingBounds:bounds.map(d),coefficientExponent:d(Math.exp(b))};
if (pearson[0].ordinaryChi1!==0 || pearson[0].ordinaryP!==1 ||
    pearson.slice(0,2).some(r=>r.chiAgreesAtDisplayPrecision||r.pAgreesAtDisplayPrecision) ||
    pearson.slice(2).some(r=>!r.chiAgreesAtDisplayPrecision||!r.pAgreesAtDisplayPrecision) ||
    contrast.WaldRoundingBounds[1]>=W || Number(contrast.coefficientExponent.toFixed(3))!==.727 ||
    nHigh+nLow!==323 || Number((10600/339).toFixed(1))!==31.3)throw Error("published aggregate check");
console.log(JSON.stringify({hainan:{readiness:{high:nHigh,low:nLow,total:nHigh+nLow,questionnaires:340,validPct:d(32300/340)},table1:pearson,table3:contrast},
 northwestPublicationControl:{adultEligibleAge:[18,49],preStrokeEmployed:339,notReturnedAt12Months:106,publishedPct:31.3,countRatioPct:d(10600/339)}},null,2));
