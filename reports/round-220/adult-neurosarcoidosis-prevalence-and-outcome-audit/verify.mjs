// Printed adult-group clinical aggregates only. Run: node verify.mjs
const fixed = (x,d=6) => Number(x.toFixed(d));
const repr = ([k,n])=>fixed(100*k/n);
function grid(n,p,decimals) {
  const factor=10**decimals;
  return [...Array(n+1).keys()].filter(k=>
      n*(2*p-1)<=200*factor*k && 200*factor*k<n*(2*p+1));
}
const world=[
  {population:"Sweden",guideAnnual:160,sourcePrevalence:160,sourceAnnual:11.5},
  {population:"US White",guideAnnual:49.8,sourcePrevalence:49.8,sourceAnnual:8.1},
  {population:"US Black",guideAnnual:141,sourcePrevalence:141.4,sourceAnnual:17.8}
].map(x=>({...x,guideNumberEqualsPrevalenceAtDisplayPrecision:
 (x.population==="US Black"?Math.round(x.sourcePrevalence):x.sourcePrevalence)===x.guideAnnual,
 guideNumberDividedByReportedAnnualIncidence:fixed(x.guideAnnual/x.sourceAnnual)}));
if(world.some(r=>!r.guideNumberEqualsPrevalenceAtDisplayPrecision)) throw Error("prevalence check");
const followed=22-2, remission=8+10;
const kept=grid(followed,82,0);
const all=grid(22,82,0);
const pet=grid(20,95,0);
const petCompatibleDenom=[...Array(23).keys()].filter(n=>n>=17&&grid(n,95,0).includes(17));
if(followed!==20||remission!==18||kept.length||all.join()!=="18"||pet.join()!=="19"||petCompatibleDenom.length) throw Error("endpoint arithmetic");
const n=481, chineseCandidate=grid(n,5655,2), medianCap=(n-1)/2;
if(chineseCandidate.join()!=="272" || medianCap!==240 || !grid(n,12,1).includes(6)) throw Error("Shanghai positive control");
console.log(JSON.stringify({
 epidemiology:{units:"per 100,000; annual incidence separately",world},
 belgianAdult:{ageAtDiagnosisRange:[22,67],included:22,lost:2,followed,
   complete:8,partial:10,oneProgressionAndOneDeath:2,remission,printedRemissionPercent:82,
   remissionPercentFollowed:repr([remission,followed]),remissionPercentFull:repr([remission,22]),
   countsAtPrinted82Followed:kept,countsAtPrinted82Full:all,
   studyMajorityAnyRelapseOrProgressionPrinted:70,
   petCounts:[17,20],petProse:85,petTable:95,petFraction:repr([17,20]),
   petCountsAtTable95WithN20:pet,petDenominatorsAtTable95WithK17UpTo22:petCompatibleDenom,
   diagnosticCategories:[5,16,1]},
 shanghaiAdult:{n,tableMedianAge:49,tableAgeRange:[19,76],discussionMedianAgeAtDiagnosis:51,
   printedAfter50Percent:56.55,roundingCompatibleAfter50Counts:chineseCandidate,
   after50IfSameSampleMedian49UpperBound:medianCap,gapAgainstUniqueCount:chineseCandidate[0]-medianCap,
   after50Fraction:repr([chineseCandidate[0],n]),neurologicInvolvementCount:6,neurologicInvolvementPercent:repr([6,n])}
},null,2));
