// Publication ledger; no network or patient data. Run: node verify.mjs
const pct=(n,d,digits)=>Number((100*n/d).toFixed(digits));
const add=ns=>ns.reduce((a,b)=>a+b,0);
const counts={openingPrinted:107,discussionDenominator:179,firstExclusionReasons:[21,6,3,14,3],afterFirstExclusion:132,secondExclusion:25,final:107};
const firstExclusionSum=add(counts.firstExclusionReasons);
const out={
 nanchang:{
  counts, firstExclusionSum,
  ifLiteralOpeningAfterFirstExclusion:counts.openingPrinted-firstExclusionSum,
  impliedOpeningFromRemainingAndStatedExclusions:counts.afterFirstExclusion+firstExclusionSum,
  ifDiscussionDenominatorAfterFirstExclusion:counts.discussionDenominator-firstExclusionSum,
  afterSecondExclusion:counts.afterFirstExclusion-counts.secondExclusion,
  controls:{
   publicationStrata:[43,64],publicationStrataSum:add([43,64]),
   poorAndGoodFunctionalOutcome:[27,80],outcomeTotal:add([27,80]),
   courseCounts:[15,92],courseTotal:add([15,92]),
   discussionFractionRoundedWholePercent:pct(107,179,0),
   finalPoorOutcomePercent:pct(27,107,1),
   finalRelapsePercent:pct(15,107,1),
   finalMonophasicPercent:pct(92,107,1)
  }
 },
 adultSpain:{
  enrolled:23,ageRange:[20,77],retainedIdiopathic:20,recurrenceInRetainedIdiopathic:4,
  recurrenceInRetainedIdiopathicPercent:pct(4,20,0),
  wholeSampleMinimalDisability:{count:12,denominator:23,roundedPercent:pct(12,23,0)},
  wholeSampleWheelchairDependent:{count:3,denominator:23,roundedPercent:pct(3,23,0)}
 }
};
console.log(JSON.stringify(out,null,2));
