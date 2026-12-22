import fs from 'node:fs';
function verify(d){
  const z=d.chineseMedia,a=d.authors,p=d.chineseJournalControl;
  const add=v=>v.reduce((s,k)=>s+k,0);
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const out={
    samePaper:z.linkedDOI===d.doi,
    displayedTotal:add(z.arms),
    authorsRandomized:add(a.randomlyAssigned.arms),
    authorsTreated:add(a.treated.arms),
    reportedGroupCountsMatchTreated:same(z.arms,a.treated.arms),
    randomizedMinusTreated:a.randomlyAssigned.total-a.treated.total,
    comparisonTableMatchesArmA:p.displayedArmA===a.treated.arms[0]
  };
  if(!out.samePaper||out.displayedTotal!==z.total||out.authorsRandomized!==a.randomlyAssigned.total||out.authorsTreated!==a.treated.total||!out.reportedGroupCountsMatchTreated||out.randomizedMinusTreated!==43||!out.comparisonTableMatchesArmA)throw new Error('Crosswalk mismatch');
  return out;
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(d),null,2)+'\n');
