import {readFileSync} from 'node:fs';

function verify(e) {
  const t=e.trial, d=e.domestic;
  const rate=label=>t.arms.find(x=>x.label===label).five_year_os_percent;
  return {
    randomized_total:t.arms.reduce((a,x)=>a+x.n,0),
    trial_five_year_os_in_domestic_order:d.five_year_os_report_order.map(rate),
    domestic_p_upper:d.p_threshold,
    author_superiority_p:t.os_superiority.p,
    author_superiority_p_below_domestic_threshold:t.os_superiority.p<d.p_threshold,
    author_noninferiority_upper_below_domestic_threshold:t.os_noninferiority.threshold<d.p_threshold
  };
}

const e=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(e),null,2)+'\n');
