"use strict";

const taiwanN = 476;
const groups = [151,314,11];
const byAnatomicSite = [23,80,4];
const byRecurrenceType = [42,51,14];

const pct = (k,d) => 100*k/d;
const sum = xs => xs.reduce((a,b) => a+b,0);

// targetTenthsPercent is in units of one tenth of a percentage point.
function matches(k,d,targetTenthsPercent) {
  return (2*targetTenthsPercent-1)*d <= 2000*k &&
         2000*k < (2*targetTenthsPercent+1)*d;
}
const published = [
  {event:"extraurinary tract recurrence",n:107,prosePctTenths:210,table1PrintedPct:"22.5"},
  {event:"cancer-related death",n:79,prosePctTenths:189,table1PrintedPct:null},
  {event:"other-cause death",n:63,prosePctTenths:126,table1PrintedPct:null}
].map(p => {
  const denominators = [];
  // If rounded percent is >= 12.55 (the smallest lower endpoint here),
  // any possible denominator is < 100*107/12.55 < 1000.
  for(let d=p.n;d<=1000;d++) if(matches(p.n,d,p.prosePctTenths)) denominators.push(d);
  return {...p,percentUsingTaiwanCohort: pct(p.n,taiwanN).toFixed(1),
    compatibleIntegerDenominators:denominators,
    compatibleDenominatorsWithinCohort:denominators.filter(n=>n<=taiwanN)};
});
if (sum(groups)!==taiwanN||sum(byAnatomicSite)!==107||sum(byRecurrenceType)!==107) throw Error("Taiwan control sums");
if (published[0].percentUsingTaiwanCohort!==published[0].table1PrintedPct) throw Error("Table 1 control");
if (published[0].compatibleDenominatorsWithinCohort.length!==0||published[2].compatibleDenominatorsWithinCohort.length!==0) throw Error("denominator limits");
const hkGroups=[309,429], excluded=[851,583,121,87], hkRegistry=2380, hkEnrolled=738;
if (sum(hkGroups)!==hkEnrolled||hkRegistry-sum(excluded)!==hkEnrolled) throw Error("CROES group arithmetic");

console.log(JSON.stringify({
  taiwan:{
    cohortN:taiwanN,
    groupsRenalPelvisUreterBoth:groups,
    recurrenceCasesByAnatomicGroup:byAnatomicSite,
    recurrenceCasesByRecurrenceType:byRecurrenceType,
    printedOutcomesAndCrudeRateReplays:published
  },
  hongKongLedRegistryReport:{
    registryN:hkRegistry,
    enrolledN:hkEnrolled,
    ureterAndRenalPelvisGroupNs:hkGroups,
    bothSitesExcluded:87,
    citation23:{citedProseCount:109,printedReferenceTitleCount:108}
  }
},null,2));
