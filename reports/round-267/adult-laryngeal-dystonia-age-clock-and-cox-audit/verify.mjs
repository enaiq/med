// Offline arithmetic on the papers' published aggregate fields.
const AGE=[{label:"age_at_onset_in_table_I",grandMean:63.43,leftMean:61.72,rightMean:66.71,printedP:.030},{label:"age_at_diagnosis_in_table_I",grandMean:49.42,leftMean:48.16,rightMean:51.84,printedP:.219}];
const AGEroles=AGE.map(q=>({...q,weightedMean:(94*q.leftMean+49*q.rightMean)/143}));
const rows=[["Sex",2.073,.291,2.073,.291],["Race",1.016,.243,4.252,.983],["Associated Tremor",1.101,.397,3.051,.853]];
const theta=.0005;
const logInterval=rows.map(([label,hr,lo,hi,p])=>{
 const center=Math.sqrt(lo*hi), implied=[Math.sqrt((lo-theta)*(hi-theta)),Math.sqrt((lo+theta)*(hi+theta))];
 const point=[hr-theta,hr+theta];
 return {label,print:{hr,lo,hi,p},impliedLogSymmetricPointCenter:center,impliedLogSymmetricPointRange:implied,hrPrintRange:point,
 intervalsIntersect:Math.max(implied[0],point[0])<=Math.min(implied[1],point[1]),roundedCenterMatches:Number(center.toFixed(3))===hr};
});
const n=20,ageLo=20,ageHi=53,leastWidth=ageHi-ageLo-1;
const adultAge={controlPool:n,matchedControls:12,meanPrinted:32,dispersionPrinted:2.5,rangePrinted:[ageLo,ageHi],roundedDispersionUpper:2.55,
 leastWidthWithRoundedEndpoints:leastWidth,ordinaryPopulationSDLower:leastWidth/Math.sqrt(2*n),ordinarySampleSDLower:leastWidth/Math.sqrt(2*(n-1)),adductor:12,abductor:2,sdGroupAges:[19,72]};
console.log(JSON.stringify({dystoniaCoalition:{laryngealOnsetN:94,extralaryngealOnsetN:49,allN:143,agePInProseAsAgeAtStudy:.03,AGEroles,sexPInCIEqualsPrintedLower:.291,logInterval},xiamen:adultAge},null,2));
