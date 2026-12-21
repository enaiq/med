import { readFileSync } from 'node:fs';
const compare = v=>{
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const add=(a,b)=>a.map((x,i)=>x+b[i]);
 const sum=x=>x.reduce((a,b)=>a+b,0);
 const ck=(x,m)=>{if(!x)throw new Error(m);};
 const a=v.authorSources,c=v.domestic.pumch,l=v.domestic.lung;
 const clean=s=>Number(s.replace(".",""));
 const hr=clean(c.hr),ci=c.hr95ci.map(clean);
 const minSep=(ci[0]-hr)*10-10;
 ck(ci[0]>hr&&minSep>0,"printed point below interval");
 ck(eq(c.months,a.mok2020.months)&&eq(c.months,a.asco2020.months),"duration value identity");
 ck(c.roleAsPrinted!==a.mok2020.role,"roles");
 ck(eq(c.fiveYearOsPct,a.mok2020.fiveYearOsPct)&&c.osHr===a.mok2020.osHr,"OS control");
 ck(eq(add(a.gadgeel2018.cnsAtBaselineN,a.gadgeel2018.noCnsAtBaselineN),v.randomized),"partition");
 ck(eq(l.cnsProgressionPct,a.peters2017.cnsProgressionEntireRandomizedAt12MonthsPct),"whole CNS fingerprint");
 ck(!eq(l.cnsProgressionPct,a.gadgeel2018.cnsAt12MonthsByBaselinePositivePct),"baseline CNS separation");
 ck(eq(l.medianPfsInSameClauseMonths,a.camidgeUpdate.invAssessedSystemicPfsBaselineCnsMedianMonths),"systemic PFS fingerprint");
 ck(eq(l.separateFirst12MonthPfsPct,a.peters2017.pfsAt12MonthsPct),"systemic 12-month PFS control");
 return {trial:v.trial,duration:{printedRole:c.roleAsPrinted,formalRole:a.mok2020.role,months:c.months,printedHr:c.hr,printed95Ci:c.hr95ci,lowerBoundMinusPoint:((ci[0]-hr)/100).toFixed(2),minimumGapAfterNearestTwoDecimalRounding:(minSep/1000).toFixed(3)},
 cns:{randomizedN:v.randomized,randomizedTotal:sum(v.randomized),wholeCohortPct:l.cnsProgressionPct,baselinePositive:{n:a.gadgeel2018.cnsAtBaselineN,pct:a.gadgeel2018.cnsAt12MonthsByBaselinePositivePct},baselineNegative:{n:a.gadgeel2018.noCnsAtBaselineN,pct:a.gadgeel2018.cnsAt12MonthsByBaselineNegativePct}},
 systemicPfsBaselineCnsMedianMonths:l.medianPfsInSameClauseMonths,positiveControls:{first12MonthWholeGroupSystemicPfsPct:l.separateFirst12MonthPfsPct,fiveYearOsPct2020:c.fiveYearOsPct,osHr2020:c.osHr}};
};
const data = JSON.parse(readFileSync(new URL('./source-values.json', import.meta.url), 'utf8'));
process.stdout.write(JSON.stringify(compare(data), null, 2) + '\n');
