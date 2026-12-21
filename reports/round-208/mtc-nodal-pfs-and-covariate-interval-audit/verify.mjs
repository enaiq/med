// Uses only published adult clinical aggregate entries.
const z975=1.959963984540054;
function pTwoSided(z){
  // erfc(|z|/sqrt(2)); composite Simpson integration over [x,14].
  const x=Math.abs(z)/Math.SQRT2;
  if(x>=14)return 0;
  function f(t){return Math.exp(-t*t);}
  const steps=20000,h=(14-x)/steps;
  let y=f(x)+f(14);
  for(let k=1;k<steps;k++) y+=(k%2?4:2)*f(x+k*h);
  return (2/Math.sqrt(Math.PI))*h*y/3;
}
const half=(digits)=>0.5*10**(-digits);
function ciScale({point,lo,hi}){
  const se=Math.log(hi/lo)/(2*z975);
  return {se,geometricCenter:Math.sqrt(lo*hi),
   nominalPUsingPointAndWidth:pTwoSided(Math.log(point)/se)};
}
const prose={point:10.28,lo:1.31,hi:80.43,p:0.026};
const table={point:1.193,lo:0.490,hi:1.292,p:0.061};
const zheN=121;
const maximumTablePoint=table.point+half(3);
const pMinEvenUsingAllZheN=pTwoSided(Math.log(maximumTablePoint)*Math.sqrt(zheN)/2);
const widestTableSE= Math.log((table.hi+half(3))/(table.lo-half(3)))/(2*z975);
const narrowestTableSE= Math.log((table.hi-half(3))/(table.lo+half(3)))/(2*z975);
const pWhenUsingPrintedPointAndWidth=[
 pTwoSided(Math.log(table.point+half(3))/narrowestTableSE),
 pTwoSided(Math.log(table.point-half(3))/widestTableSE)
];
const logCenterWindow=[
 Math.sqrt((table.lo-half(3))*(table.hi-half(3))),
 Math.sqrt((table.lo+half(3))*(table.hi+half(3)))
];
const adjusted={point:4.159,lo:2.734,hi:5.584,wald:10.235,p:0.002};
const hxiN=128;
const seFromPrintedAdjustedWald=Math.log(adjusted.point)/Math.sqrt(adjusted.wald);
const adjustedWaldLimits=[
 adjusted.point*Math.exp(-z975*seFromPrintedAdjustedWald),
 adjusted.point*Math.exp(z975*seFromPrintedAdjustedWald)
];
const hxiWidestIntervalSE=Math.log((adjusted.hi+half(3))/(adjusted.lo-half(3)))/(2*z975);
const hxiBinaryLogisticSEMin=4/Math.sqrt(hxiN);
const hxiDFSETE={point:11.61,lo:1.47,hi:91.71,p:0.02};
const minCIGap=(prose.lo-half(2))-(table.hi+half(3));
if(minCIGap<0.01249 || pMinEvenUsingAllZheN<0.33 ||
  pWhenUsingPrintedPointAndWidth[0]<0.47 || logCenterWindow[1]>0.797 ||
  adjustedWaldLimits[0]>1.74 || adjustedWaldLimits[1]<9.95 ||
  hxiWidestIntervalSE>=hxiBinaryLogisticSEMin ||
  Number(ciScale(hxiDFSETE).nominalPUsingPointAndWidth.toFixed(2))!==hxiDFSETE.p)
  throw Error("check failed");
console.log(JSON.stringify({
 zhejiang:{zheN,matchedPairs:38,endpoint:"structural recurrence PFS",prose,table,
  seerEligibilityN:1009,seerMatchedPairs:73,seerEndpoint:"all-cause overall survival",
  minimumPrintedConfidenceIntervalGap:minCIGap,
  tableArithmetic:ciScale(table),logCenterWindow,pWhenUsingPrintedPointAndWidth,
  modelBasedLowerBoundIfSingleEventPerPerson:{
   seMinimum:2/Math.sqrt(zheN),pointMaximum:maximumTablePoint,
   pMinimum:pMinEvenUsingAllZheN}},
 huaxi:{hxiN,ageEligibility:"strictly above 18",oddsRatioField:"extra-thyroidal extension",
  adjusted,arithmeticCICenter:(adjusted.lo+adjusted.hi)/2,
  logScaleGeometricCenter:Math.sqrt(adjusted.lo*adjusted.hi),
  adjustedWaldLimits,seFromPrintedAdjustedWald,hxiWidestIntervalSE,hxiBinaryLogisticSEMin,
  diseaseFreeSurvivalSeparateEndpoint:{publishedTotalRecurrencesOrDistantMetastases:10,
   sameField:hxiDFSETE,check:ciScale(hxiDFSETE)}}
},null,2));
