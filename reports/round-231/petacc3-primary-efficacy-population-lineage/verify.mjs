import { readFileSync } from 'node:fs';
const compare = m=>{
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const sum=a=>a.reduce((x,y)=>x+y,0);const ck=(ok,l)=>{if(!ok)throw Error(l);};
 const w=m.wjg,o=m.original,p=m.chinesePositiveControl;
 const primaryRates=eq([w.dfsPct,w.osPct],[o.dfsPct,o.osPct]);
 const pValues=eq([w.logRankDfsP,w.logRankOsP],[o.logRankDfsP,o.logRankOsP]);
 const positive=eq(p.dfsPct,o.dfsPct)&&p.logRankDfsP===o.logRankDfsP;
 ck(sum(w.armSizesAsListed)===w.totalAsListed,"WJG displayed total");
 ck(w.totalAsListed!==o.mainEfficacyN,"distinct analysis size");
 ck(primaryRates&&pValues&&positive,"printed fingerprint and control");
 ck(o.mainAgeEligibilityYears[0]>=18,"adult age condition");
 return {trial:m.trial,displayedArms:w.armSizesAsListed,displayedTotal:w.totalAsListed,originalPrimaryEfficacyPopulation:o.primaryPopulation,
   originalPrimaryEfficacyN:o.mainEfficacyN,displayedTotalMinusPrimaryEfficacyN:w.totalAsListed-o.mainEfficacyN,
   fiveYearDfsPercent:o.dfsPct,fiveYearOsPercent:o.osPct,logRankP:{dfs:o.logRankDfsP,os:o.logRankOsP},
   fourRateMatches:primaryRates,twoPMatches:pValues,chineseJournalControlMatches:positive};
};
const source = JSON.parse(readFileSync(new URL('./source-values.json', import.meta.url), 'utf8'));
process.stdout.write(JSON.stringify(compare(source), null, 2) + '\n');
