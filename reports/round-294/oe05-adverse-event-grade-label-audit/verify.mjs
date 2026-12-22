import fs from 'node:fs';
function verify(d) {
  const a = d.author, b = d.domestic;
  const equal = (a,b) => JSON.stringify(a) === JSON.stringify(b);
  if (!equal(a.event_count,b.event_count) || b.severity_label !== null || a.severity_label !== "grade 3 or 4")
    throw Error("Unexpected event numbers or labels");
  const percentages = a.event_count.map((n,i) => Number((100*n/a.event_denominators[i]).toFixed(6)));
  const rounded = percentages.map(p => Math.round(p));
  const randomized_total = a.randomized_n.reduce((p,n)=>p+n,0);
  const matchingOS = equal(a.median_os_months,b.median_os_months) && a.os_hr===b.os_hr && equal(a.os_ci,b.os_ci);
  if (!equal(rounded,a.published_whole_pct) || randomized_total !== a.randomized_total ||
      randomized_total !== b.randomized_total || !equal(a.randomized_n,b.randomized_n) || !matchingOS) throw Error("Unexpected controls");
  return {arm_order:d.arm_order,event_counts:a.event_count,domestic_number_severity:b.severity_label,
    author_number_severity:a.severity_label,author_event_denominators:a.event_denominators,
    author_recalculated_percentages:percentages,author_round_whole_percent:rounded,
    randomized_arm_n:a.randomized_n,randomized_total,matching_OS_publication_controls:matchingOS};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
