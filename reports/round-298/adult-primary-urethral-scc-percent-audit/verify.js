"use strict";
const denominator = 1907;
const rows = [
  { label: "urothelial", count: 1009, tableTenth: 529, proseTenth: 529 },
  { label: "squamous-cell", count: 455, tableTenth: 239, proseTenth: 236 },
  { label: "adenocarcinoma", count: 278, tableTenth: 146, proseTenth: 146 },
  { label: "other", count: 165, tableTenth: 87, proseTenth: 87 }
];
const fits = (k,n,t) => (2*t-1)*n <= 2000*k && 2000*k < (2*t+1)*n;
const sum = rows.reduce((z,r)=>z+r.count,0);
const replay = rows.map(r=>({...r, percent:100*r.count/denominator,
  tableMatches:fits(r.count,denominator,r.tableTenth), proseMatches:fits(r.count,denominator,r.proseTenth)}));
const selected=rows[1];
const fittingDenominators=[];
for(let n = selected.count; n <= Math.floor(2000*selected.count/(2*selected.proseTenth-1)); n++)
 if(fits(selected.count,n,selected.proseTenth))fittingDenominators.push(n);
if(sum!==denominator || replay.some(r=>!r.tableMatches) || replay.filter(r=>!r.proseMatches).length!==1 ||
   replay[1].proseMatches || fittingDenominators.length!==9 || fittingDenominators[0]!==1924 ||
   fittingDenominators.at(-1)!==1932)throw Error("printed counts or integer rounding");
console.log(JSON.stringify({
  mainDOI:"10.3389/fonc.2020.629692", denominator, countSum:sum, displayedUnits:"tenths of one percent",
  rows:replay,
  conditionalDenominatorsFor455At23Point6:fittingDenominators,
  anyConditionalDenominatorWithinPublishedParent:fittingDenominators.some(d=>d<=denominator),
  separateShanghaiCohort:{ DOI:"10.1177/1557988318782095", count:18, minAgeYears:52,maxAgeYears:69 }
},null,2));
