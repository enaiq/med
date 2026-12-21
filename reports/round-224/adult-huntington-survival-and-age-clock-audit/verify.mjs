// 可离线复验的原刊汇总。执行：node verify.mjs
const dec = (v, digits=8) => Number(v.toFixed(digits));
const observations = {
  chinese: {observedDeathsInitially:97, excludedForDuration:7, onsetAgeRange:[21,70],
    meanOnsetAge:42.9, meanAgeAtDeath:56.2, durationMean:13.3, durationMedian:11},
  dutch: {died:800, stillAlive:306, lifeTableN:1106, lifeTableMedian:16.2, meanDurationDied:15.6,
    ageGte20Groups:[[20,34,274,17.0],[35,49,510,16.3],[50,null,257,15.6]]},
  discussion: {linkedReferenceNumber:2, attributedN:800, reproducedMedian:16.2},
};
const c=observations.chinese, d=observations.dutch, a=observations.discussion;
const rows = [
  // label, mean age onset (tenths), mean diagnosis age (tenths), mean DOD (tenths)
  ['adult_21_59_all',414,467,53],['adult_21_59_male',407,461,54],['adult_21_59_female',420,473,53],
  ['older_60_plus_all',637,696,58],['older_60_plus_male',637,708,56],['older_60_plus_female',600,665,65],
];
// Work with integer hundredths. A displayed 60 without decimal has a ±0.5-year
// closure, deliberately generous; otherwise let all rounding endpoints be closed.
const window = (v,halfhundredths=5) => [v*10-halfhundredths,v*10+halfhundredths];
const checkedRows = rows.map(([label,aa,ad,dod])=>{
  const ah=label==='older_60_plus_female'?50:5;
  const dH=window(ad), aH=window(aa,ah), ddH=window(dod);
  const diffH=[dH[0]-aH[1],dH[1]-aH[0]];
  return {group:label, printedOnsetAge:aa/10,printedDiagnosisAge:ad/10,printedDelay:dod/10,
    centerDifference:(ad-aa)/10,centerMatches:(ad-aa)===dod,
    differenceWindow:diffH.map(x=>x/100),printedDelayWindow:ddH.map(x=>x/100),
    minimumGap:Math.max(diffH[0]-ddH[1],ddH[0]-diffH[1],0)/100};
});
const n=7, maxM=window(637)[1], maxF=window(600,50)[1];
const upper=((n-1)*maxM+maxF)/n, lower=window(637)[0];
const ans={
  observations,
  reference:{chineseDurationN:c.observedDeathsInitially-c.excludedForDuration,
    chineseMeansDifference:dec(c.meanAgeAtDeath-c.meanOnsetAge),
    dutchLifeTableNCheck:d.died+d.stillAlive,
    lifeTableNMinusAttributedN:d.lifeTableN-a.attributedN,
    distinctPublishedMedianDifferenceOnly:dec(d.lifeTableMedian-c.durationMedian)},
  weightedOlderOnsetMeans:{totalN:n, maleMeanUpperUsed:maxM/100, femaleMeanUpperUsed:maxF/100,
    overallAgeMeanUpper:dec(upper/100), printedOverallAgeMeanLower:lower/100,
    minimumGap:dec((lower-upper)/100)},
  table2AgeClock:checkedRows,
};
if (ans.reference.chineseDurationN!==90 || ans.reference.dutchLifeTableNCheck!==d.lifeTableN ||
    ans.reference.chineseMeansDifference!==c.durationMean || ans.reference.lifeTableNMinusAttributedN!==306 ||
    ans.weightedOlderOnsetMeans.minimumGap<=0 || checkedRows.filter(v=>v.centerMatches).length!==4 ||
    checkedRows.find(v=>v.group==='older_60_plus_male').minimumGap!==1.35) throw Error('aggregate cross-check');
console.log(JSON.stringify(ans,null,2));
