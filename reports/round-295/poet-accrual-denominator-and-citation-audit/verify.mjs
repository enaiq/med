import fs from 'node:fs';
function verify(d) {
  const a=d.first_report, b=d.consensus, c=d.longer_report;
  const pct=(count,base)=>Number((100*count/base).toFixed(6));
  const whole=[a.randomized_n,a.eligible_evaluated_n].map(n=>pct(n,a.planning_n));
  const target=Math.round(10*b.printed_recruited_of_planned_pct);
  const fits=n=>  (2*target-1)*a.planning_n <= 2000*n && 2000*n < (2*target+1)*a.planning_n;
  const n_candidates=Array.from({length:a.planning_n+1},(_,i)=>i).filter(fits);
  const m=b.adjacent_citations.map(e=>({id:e.id,printed_subject:e.prose_trial,listed_trial:e.bibliography_trial,doi:e.doi}));
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  if (n_candidates.length || whole.some(p=>Math.round(p*10)===target) || a.eligible_evaluated_n!==c.randomized_and_eligible_n
      || !same(a.three_year_os_pct,b.printed_three_year_os_pct) || a.probability_p!==b.printed_probability_p
      || m[0].listed_trial!=="PRODIGY" || m[1].listed_trial!=="POET" || m[1].doi!==c.doi) throw Error("Unexpected roles");
  return {planned_n:a.planning_n,randomized_n:a.randomized_n,eligible_evaluated_n:a.eligible_evaluated_n,
    printed_percent:b.printed_recruited_of_planned_pct,first_report_percentages:whole,
    ordinary_nearest_0_1_percent_integer_n_candidates_fixed_354:n_candidates,citation_roles:m,
    matching_first_report_OS:true,long_version_three_year_OS:c.three_year_os_pct};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
