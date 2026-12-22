// Run: node verify.mjs > results.json
// Published separate aggregate fields only. No joint classification is fitted or constructed.
const size = {all:627, development:502, validation:125};
const observed = {positive:36, negative:89};
const predicted = {positive:32, negative:93};
const printed = {countAdjacentToNegative:4, accuracyTenthsPercent:952, specificityTenthsPercent:960, sensitivityTenthsPercent:889};
function countOptions(n,t){
  // Exact nearest 0.1 percentage-point interval: [t-0.5,t+0.5) tenths.
  return Array.from({length:n+1},(_,k)=>k).filter(k=>(2*t-1)*n<=2000*k && 2000*k<(2*t+1)*n);
}
function percent(k,n){return Number((100*k/n).toFixed(10));}
const n=size.validation;
const a=countOptions(n,printed.accuracyTenthsPercent);
const ss=countOptions(observed.negative,printed.specificityTenthsPercent);
const se=countOptions(observed.positive,printed.sensitivityTenthsPercent);
const f=printed.countAdjacentToNegative;
const center=printed.specificityTenthsPercent;
const percentPointCandidates=[
  {k:Math.floor(observed.negative*center/1000),percent:percent(Math.floor(observed.negative*center/1000),observed.negative)},
  {k:Math.ceil(observed.negative*center/1000),percent:percent(Math.ceil(observed.negative*center/1000),observed.negative)}
];
if (size.development+n!==size.all || observed.positive+observed.negative!==n || predicted.positive+predicted.negative!==n ||
    a.join()!=="119" || ss.length!==0 || se.join()!=="32" || n-f!==121) throw Error("published aggregate arithmetic check");
console.log(JSON.stringify({
  printed: {size,observedTotalByClass:observed,predictedTotalByClass:predicted,...printed},
  specificity: {denominator:observed.negative,numberOfCompatibleIntegerNumerators:ss.length,
    countIntervalForPrintedRounding:[(2*center-1)*observed.negative/2000,(2*center+1)*observed.negative/2000],nearestNumerators:percentPointCandidates},
  accuracy: {ordinaryCountOptionsForPrintedAccuracy:a, equivalentErrorCountForPrintedAccuracy:a.map(k=>n-k),
    conditionalCorrectCountIfFourAreAllErrors:n-f,conditionalPercentIfFourAreAllErrors:percent(n-f,n)},
  sensitivityPositiveControl: {denominator:observed.positive,compatibleNumerators:se,percent:percent(se[0],observed.positive)},
  studySetPositiveControl: {development: size.development, validation: n, total:size.development+n,
    developmentPercent:percent(size.development,size.all),validationPercent:percent(n,size.all)}
},null,2));
