import { readFileSync } from 'node:fs';
const review = d => {
  const eq = (a,b) => JSON.stringify(a)===JSON.stringify(b);
  const sum = v => v.reduce((a,b)=>a+b,0);
  const assert = (ok,l) => { if(!ok) throw new Error(l); };
  const {table13:s,table19:e,ittN} = d.regulatory;
  const columns = [0,1];
  const small = columns.map(j=>s.nodeNegative[j]+s.nodePositive[j]);
  const rec = columns.map(j=>e.distantRecurrence[j]+e.locoregionalRecurrence[j]);
  const all = columns.map(j=>rec[j]+e.contralateralBreastCancer[j]+e.deathWithoutPriorIDFSEvent[j]);
  const roundedPct = e.estimated3YearIdfsPct.map(x=>Number(x).toFixed(1));
  assert(s.relation==="strictly below"&&s.sizeCutoffCm===d.domestic.small.cutoffCm,"size threshold");
  assert(eq(small,[144,128])&&sum(small)===272,"small size strata");
  assert(eq(all,e.eventN)&&eq(all,d.domestic.events.reportedEventN),"component accounting");
  assert(eq(roundedPct,d.domestic.small.threeYearPct)&&eq(roundedPct,d.firstAuthor.estimated3YearIdfsPct),"same rounded iDFS rates");
  assert(sum(d.firstAuthor.randomizedN)===d.firstAuthor.randomizedTotal,"randomized totals");
  return {trial:d.trial,size:{strictlyUnderOneCmByArm:small,pooledCount:sum(small),nodeNegative:s.nodeNegative,nodePositive:s.nodePositive},
    firstEvents:{locoregionalOrDistantRecurrenceByArm:rec,contralateral:e.contralateralBreastCancer,deathWithoutPriorEvent:e.deathWithoutPriorIDFSEvent,
      completeComposite:all},threeYearIdfsPercentRounded:roundedPct,randomized:{n:d.firstAuthor.randomizedN,total:sum(d.firstAuthor.randomizedN)},itt:{n:ittN,total:sum(ittN)}};
};
const data = JSON.parse(readFileSync(new URL('./source-values.json', import.meta.url), 'utf8'));
process.stdout.write(JSON.stringify(review(data), null, 2) + '\n');
