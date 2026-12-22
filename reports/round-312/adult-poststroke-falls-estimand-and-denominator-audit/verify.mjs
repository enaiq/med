// Run: node verify.mjs > results.json
// Table 1 published ZOU counts and published abstract counts only.
const raw={parent:7430,fallSelected:624,mildOrNoInjury:498,serious:126,
  younger:{n:194,serious:21,other:173},older:{n:430,serious:105,other:325}};
const abstract={n:469,falls:115,reportedPct:24.4};
const d=x=>Number(x.toFixed(10));
const pct=(a,b)=>d(100*a/b);
const ratio=(raw.older.serious/raw.older.n)/(raw.younger.serious/raw.younger.n);
const odds=(raw.older.serious/raw.older.other)/(raw.younger.serious/raw.younger.other);
if(raw.younger.serious+raw.older.serious!==raw.serious || raw.younger.other+raw.older.other!==raw.mildOrNoInjury ||
   raw.younger.n+raw.older.n!==raw.fallSelected || raw.serious+raw.mildOrNoInjury!==raw.fallSelected ||
   Number(odds.toFixed(2))!==2.66 || Number((100*abstract.falls/abstract.n).toFixed(1))===abstract.reportedPct)
   throw Error("published-count arithmetic checks");
console.log(JSON.stringify({zou:{
   counts:raw,
   table1ProportionsPercent:{older:pct(raw.older.serious,raw.older.n),younger:pct(raw.younger.serious,raw.younger.n)},
   crudeOddsRatio:d(odds),crudeProportionRatio:d(ratio),
   printedGroupRatioCrossChecks:{fallSelectedOverParentPct:pct(raw.fallSelected,raw.parent),seriousOverFallSelectedPct:pct(raw.serious,raw.fallSelected)}
 },
 hainanLedAbstract:{
   displayed:abstract,fullDenominatorUnweightedPct:pct(abstract.falls,abstract.n),
   ordinaryAtOneDecimal:Number((100*abstract.falls/abstract.n).toFixed(1)),
   displayIntervalPercent:[24.35,24.45]
 }},null,2));
