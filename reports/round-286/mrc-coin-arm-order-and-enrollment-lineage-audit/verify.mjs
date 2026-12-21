import {readFileSync} from 'node:fs';

function verify(e) {
  const S=e.sources,M=S.main,C=S.cn,F=S.full,A=S.companion;
  const sum=a=>a.reduce((x,k)=>x+k,0);
  const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const assert=(v,k)=>{if(!v)throw Error(k)};
  const roles=Object.fromEntries(M.wildTypeRoles.map((role,i)=>[role,M.wildTypeMedianOS[i]]));
  const normalized=C.sentenceOrder.map(x=>roles[x]);
  const counts={whole:F.wholeRandomized,comparisonAB:sum(M.armCounts),primaryRoleSubset:sum(M.wildTypeCounts),armC:A.armCounts[1]};
  assert(counts.comparisonAB===F.pairwiseABRandomized&&counts.comparisonAB+counts.armC===counts.whole&&C.trialContextCount===counts.whole,"nested, not interchangeable denominator roles");
  assert(equal(M.comparisonArms,["A","B"])&&equal(A.publishedComparisonArms,["A","C"])&&A.armCounts[0]===M.armCounts[0],"companion trial comparison shares the A arm");
  assert(!equal(C.displayMedianMonthsInSentenceOrder,normalized)&&equal(C.displayMedianMonthsInSentenceOrder,normalized.slice().reverse()),"same reported median values in opposite arm order");
  assert(S.adult.adultMinAge===18,"adult inclusion as abstracted in published NIHR report");
  return {packet:e.packet,wholeAndSubsets:counts,countryTextOrder:C.sentenceOrder,chinaPublishedMedians:C.displayMedianMonthsInSentenceOrder,originalMediansInSameOrder:normalized,originalMediansInOriginalOrder:roles,wildTypeArmCounts:M.wildTypeCounts,hazardRatio:M.hr,p:M.p,adultMinYearsAccordingToNIHR:S.adult.adultMinAge};
}

const data=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(data),null,2)+'\n');
