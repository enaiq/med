// Node.js. Offline. Published group numbers only.
const source={literature:{included:116,paraneoplasticCause:60,outcomeKnown:115,totalDeathsAtReportedOutcome:28},
 mayo:{adultOnsetN:21,onsetAgeRange:[27,78],followUpAtLeastOneMonthN:19,reportedOutcomeCounts:{remission:13,improved:3,death:3}}};
const a=source.literature,b=source.mayo;
const unresolved=a.included-a.outcomeKnown;
const maxDeaths=a.totalDeathsAtReportedOutcome+unresolved;
const r={source,literature:{paraneoplasticEtiologyPercentAmongIncluded:100*a.paraneoplasticCause/a.included,
  deathPercentAmongOutcomeKnown:100*a.totalDeathsAtReportedOutcome/a.outcomeKnown,missingOutcomeCount:unresolved,
  conditionalMaxDeathsWithNoOtherMissing: maxDeaths,conditionalMaxPercentAmongAllIncluded:100*maxDeaths/a.included,
  printedEtiologyCountMinusRecordedDeaths:a.paraneoplasticCause-a.totalDeathsAtReportedOutcome},
 mayo:{outcomeCountSum:Object.values(b.reportedOutcomeCounts).reduce((x,y)=>x+y,0),followUpAtLeastOneMonthFraction:b.followUpAtLeastOneMonthN/b.adultOnsetN}};
if(r.mayo.outcomeCountSum!==b.followUpAtLeastOneMonthN||unresolved!==1||maxDeaths>=a.paraneoplasticCause)throw Error("Aggregate check");
console.log(JSON.stringify(r,null,2));
