// R205. Runs offline; all inputs are published group statistics.
const nInitial=210, nFollow=168, nHeadacheReturn=18, nConfirmed=9, meanMonths=37.5;
function percentage(n,d){return 100*n/d;}
function compatibleResponseDenominators(n,maxD,valueInTenths) {
 return Array.from({length:maxD-n+1},(_,i)=>n+i).filter(d=>{
  const z=2*(1000*n-valueInTenths*d);
  return -d<=z && z<d;
 });
}
function poissonCdf(k,mu) {
 let p=Math.exp(-mu), F=p;
 for(let i=1;i<=k;i++){p*=mu/i;F+=p;}
 return F;
}
function invertCdf(k,p) {
 let lo=0,hi=1;
 while(poissonCdf(k,hi)>p)hi*=2;
 for(let i=0;i<100;i++){
  const m=(lo+hi)/2;
  if(poissonCdf(k,m)>p)lo=m;else hi=m;
 }
 return (lo+hi)/2;
}
const muLo=invertCdf(nConfirmed-1,0.975),
      muHi=invertCdf(nConfirmed,0.025),
      nominalYears=nFollow*meanMonths/12,
      yearsLower=nFollow*(meanMonths-0.05)/12,
      yearsUpper=nFollow*(meanMonths+0.05)/12;
const rate=k=>100*k/nominalYears;
const R={
 ChangshaAbstract:{
  total:60, onsetAgeRange:[20,64],
  printedBeforeAge40Percent:60,
  countCandidateForThatRate:36,
  statedHeadacheLocationDifference:"text: no difference; same clause P<0.05"
 },
 TaipeiAuthorAbstract:{
  initial:nInitial,followed:nFollow,printedResponsePercent:80.8,
  percentIfInitialUsed:percentage(nFollow,nInitial),
  compatibleOrdinaryDenominatorRange:[nFollow,nInitial],
  compatibleOrdinaryDenominators:compatibleResponseDenominators(nFollow,nInitial,808),
  candidateFractionPercent:percentage(nFollow,208),
  printedHeadacheReturnCount:nHeadacheReturn, printedRecurrentCount:nConfirmed,
  percentHeadacheReturn:percentage(nHeadacheReturn,nFollow),
  percentConfirmedWithinFollowed:percentage(nConfirmed,nFollow),
  percentConfirmedWithinHeadacheReturn:percentage(nConfirmed,nHeadacheReturn),
  printedRatePer100PersonYears:1.71,
  printedInterval:[1.68,1.75],
  meanFollowupMonths:meanMonths, exposureApproximationYears:nominalYears,
  exposureApproximationRangeWithRounding:[yearsLower,yearsUpper],
  pointRateApproximation:rate(nConfirmed),
  fixedExposurePoisson:{
   exact95PercentCountMeanLimits:[muLo,muHi],
   exact95PercentRateInterval:[rate(muLo),rate(muHi)],
   endpointRangeFromRoundedExposure:[
    [100*muLo/yearsUpper,100*muLo/yearsLower],
    [100*muHi/yearsUpper,100*muHi/yearsLower]
   ],
   ratioOfUpperToLowerIndependentOfExposure:muHi/muLo,
   upperBoundOnPrintedEndpointRatioWithRounding:1.755/1.675
  }
 },
 citingReview:{
  originalFollowed:168,reviewFollowed:169,
  samePrintedHeadacheReturnCount:18,
  samePrintedFollowUpMonths:37.5,
  samePrintedRecurrentCount:9,
  downstreamPrintedRecurrentPercent:5.4,
  ordinaryRateOriginal:percentage(9,168),
  ordinaryRateReviewBase:percentage(9,169),
  percentConditionalOnSymptomReturn:percentage(9,18)
 }
};
if(R.TaipeiAuthorAbstract.compatibleOrdinaryDenominators.join(",")!=="208")throw Error("response denominator");
if(R.TaipeiAuthorAbstract.fixedExposurePoisson.ratioOfUpperToLowerIndependentOfExposure<=R.TaipeiAuthorAbstract.fixedExposurePoisson.upperBoundOnPrintedEndpointRatioWithRounding)throw Error("interval ratio");
if(R.citingReview.ordinaryRateOriginal.toFixed(1)!=="5.4"||R.citingReview.ordinaryRateReviewBase.toFixed(1)!=="5.3")throw Error("reference percentages");
console.log(JSON.stringify(R,null,2));
