const report = {
  // Wu et al., Results ("Clinical profile of CH patients" and "Sub-study 1"),
  // n counts at separate selection stages. No participant records used.
  taipei:{surveyCompleted:168,symptomBeforeBout:149,reportedPredictionAmongSymptomatic:86,
          rhythmicityAllTenthsPercent:625,rhythmicityPredictionTenthsPercent:721,
          rhythmicityComparisonTenthsPercent:534,printedPearsonP:"0.009"},
  // Zhang et al., Methods and Results ("Telephone validation and measurement agreement").
  beijing:{finalAnalysis:366,firstScreen:385,contactedForValidation:80,interviews:60,
           eligibleInterviews:56,definiteTelephone:55,reportedHospitalDiagnosis:197,
           readilyRecognized:202,additionalOperationalGroup:77}
};
function fractionCandidates(printed,dmax,min=1){
  // One decimal percent: q is tenths of one percentage point. Compare exact integers.
  const r=[];
  for(let d=min;d<=dmax;d++)for(let n=0;n<=d;n++){
    if((2*printed-1)*d<=2000*n&&2000*n<(2*printed+1)*d)r.push([n,d]);
  }
  return r;
}
const percent=(x,n)=>100*x/n;
// Composite Simpson of the standard normal density from z to 12.
// At the observed |z| the integration remainder <1e-8; beyond 12 it is negligible.
function twoNormal(z){
  const steps=32768,h=(12-z)/steps,f=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
  let s=f(z)+f(12);
  for(let i=1;i<steps;i++)s+=(i%2?4:2)*f(z+i*h);
  return 2*s*h/3;
}
function pearson(a,n,b,m){
  const c=n-a,d=m-b;
  const chi=(n+m)*(a*d-b*c)**2/(n*m*(a+b)*(c+d));
  return {chi,p:twoNormal(Math.sqrt(chi))};
}
function binomialInclusiveTail(n,k,p,up){
  let choose=1,total=0;
  for(let j=0;j<=n;j++){
    if(up?j>=k:j<=k)total+=choose*p**j*(1-p)**(n-j);
    choose=choose*(n-j)/(j+1);
  }
  return total;
}
function exactCI(k,n){
  const b=(fn,increasing)=>{
    let lo=0,hi=1;
    for(let i=0;i<45;i++){
      const m=(lo+hi)/2;
      if((fn(m)<.025)===increasing)lo=m;else hi=m;
    }
    return (lo+hi)/2;
  };
  return [b(p=>binomialInclusiveTail(n,k,p,true),true),b(p=>binomialInclusiveTail(n,k,p,false),false)];
}
const A=report.taipei,B=report.beijing;
const n=A.surveyCompleted,caseN=A.reportedPredictionAmongSymptomatic,restN=n-caseN,symptomaticRestN=A.symptomBeforeBout-caseN;
const totalRhythm=fractionCandidates(A.rhythmicityAllTenthsPercent,n,n)[0][0];
const caseRhythm=fractionCandidates(A.rhythmicityPredictionTenthsPercent,caseN,caseN)[0][0];
const comparisonRhythm=totalRhythm-caseRhythm;
const pfull=pearson(caseRhythm,caseN,comparisonRhythm,restN);
const pos=fractionCandidates(A.rhythmicityPredictionTenthsPercent,caseN);
const neg=fractionCandidates(A.rhythmicityComparisonTenthsPercent,restN);
const combinations=pos.flatMap(([x,d])=>neg.map(([y,e])=>({fractions:[[x,d],[y,e]],p:pearson(x,d,y,e).p})));
const validPRange=[Math.min(...combinations.map(x=>x.p)),Math.max(...combinations.map(x=>x.p))];
const ci=exactCI(B.definiteTelephone,B.eligibleInterviews).map(p=>percent(p,1));
const out={
  taipei:{
    denominators:{all:n,symptomatic:A.symptomBeforeBout,predictionWithinSymptomatic:caseN,allOthers:restN,symptomaticOthers:symptomaticRestN},
    positiveControl:{symptomFraction:[A.symptomBeforeBout,n],symptomPercent:percent(A.symptomBeforeBout,n),
                     predictorGivenSymptomFraction:[caseN,A.symptomBeforeBout],predictorGivenSymptomPercent:percent(caseN,A.symptomBeforeBout),
                     predictorCountPerEnrolleePercent:percent(caseN,n)},
    sameCompleteUnweightedWholeCohortAssumption:{allRhythm:[totalRhythm,n],predictorRhythm:[caseRhythm,caseN],
      comparisonRhythm:[comparisonRhythm,restN],comparisonRhythmPercent:percent(comparisonRhythm,restN),pearson:pfull},
    reported534OnFixedOtherDenominators:{
      allOthers:fractionCandidates(A.rhythmicityComparisonTenthsPercent,restN,restN),
      symptomaticOthers:fractionCandidates(A.rhythmicityComparisonTenthsPercent,symptomaticRestN,symptomaticRestN)},
    smallerUnweightedAvailableCaseCandidates:{predictor:pos,allOther:neg,
      symptomaticOthers:fractionCandidates(A.rhythmicityComparisonTenthsPercent,symptomaticRestN),pearsonPRange:validPRange}
  },
  beijing:{
    telephoneEligibility:{contact:[B.interviews,B.contactedForValidation],validationCoverage:[B.eligibleInterviews,B.finalAnalysis]},
    exactTelephoneCheck:{fraction:[B.definiteTelephone,B.eligibleInterviews],percent:percent(B.definiteTelephone,B.eligibleInterviews),ciPercent:ci},
    differentLevels:{formalHospitalDiagnosis:[B.reportedHospitalDiagnosis,B.finalAnalysis],
                     extraOperationalGroup:[B.additionalOperationalGroup,B.finalAnalysis],
                     sameGroupAmongPrimary:[B.additionalOperationalGroup,B.readilyRecognized+B.additionalOperationalGroup]}
  }
};
if(totalRhythm!==105||caseRhythm!==62||comparisonRhythm!==43)throw Error("rhythmicity margin");
if(pfull.p.toFixed(3)!==A.printedPearsonP||validPRange[0]<=.0095)throw Error("Pearson");
if(ci[0].toFixed(1)!=="90.4"||ci[1].toFixed(1)!=="100.0")throw Error("binomial");
console.log(JSON.stringify(out,null,2));
