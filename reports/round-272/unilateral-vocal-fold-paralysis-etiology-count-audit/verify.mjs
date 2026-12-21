// 公开刊载组级数字；node verify.mjs > results.json
const F=x=>Number(x.toFixed(9));
const n=178,N=194;
const p=(x,d)=>F(100*x/d);
function possibleDenominator(x,y,upper){
  const out=[];
  for(let d=x;d<=upper;d++) if((2*y-1)*d<=2000*x&&2000*x<(2*y+1)*d)out.push(d);
  return out;
}
const taiwan={N,nUnilateral:n,nBilateral:16,left:122,right:56,overallObservedAgeRange:[16,94],
  surgery:{sexUnilateral:[58,52],printedUnilateral:113,printedUnilateralPercent:61.7,bilateral:9,allSides:119},
  neoplasm:{sexUnilateral:[20,11],printedUnilateral:31,printedUnilateralPercent:37.3,bilateral:3,allSides:34}};
const s=taiwan.surgery,q=taiwan.neoplasm,add=a=>a[0]+a[1];
const derived={
  surgerySubtotalFromSex:add(s.sexUnilateral),
  surgerySubtotalFromAllMinusBilateral:s.allSides-s.bilateral,
  surgeryPrintedSubtotalAsPercentOfUnilateral:p(s.printedUnilateral,n),
  surgeryComputedSubtotalAsPercentOfUnilateral:p(add(s.sexUnilateral),n),
  surgeryComputedTruncatedTenths:Math.floor(1000*add(s.sexUnilateral)/n)/10,
  surgeryDenominatorCandidatesForPrintedCountPercent:possibleDenominator(s.printedUnilateral,617,N),
  neoplasmSubtotalFromSex:add(q.sexUnilateral),
  neoplasmSubtotalFromAllMinusBilateral:q.allSides-q.bilateral,
  neoplasmPercentOfUnilateral:p(q.printedUnilateral,n),
  neoplasmDenominatorCandidatesForPrintedCountPercent:possibleDenominator(q.printedUnilateral,373,N)
};
const beijing={n:29,observedAgeRange:[14,75],voiceImproved:[15,6],voiceNormalized:[7,2],
  reportedVoiceImproved:21,reportedVoiceNormalized:9,reportedMotionImproved:15,reportedMotionNormalized:7};
const beijingDerived={voiceImproved:add(beijing.voiceImproved),voiceNormalized:add(beijing.voiceNormalized),
  allGroupPercentages:[21,9,15,7].map(k=>p(k,beijing.n))};
if(taiwan.nUnilateral+taiwan.nBilateral!==N||taiwan.left+taiwan.right!==n||derived.surgerySubtotalFromSex!==110||derived.surgerySubtotalFromAllMinusBilateral!==110||derived.surgeryComputedTruncatedTenths!==61.7||derived.surgeryDenominatorCandidatesForPrintedCountPercent.join()!=="183"||derived.neoplasmDenominatorCandidatesForPrintedCountPercent.join()!=="83"||beijingDerived.voiceImproved!==21||beijingDerived.voiceNormalized!==9)throw new Error("Aggregate arithmetic does not close");
console.log(JSON.stringify({taiwan,derived,beijing,beijingDerived,frenchAdultAbstract:{isolatedImmobilityN:994,paralysisPercent:91,ankylosisPercent:9}},null,2));
