import fs from 'node:fs';
function verify(d) {
  const y = x => Number(x.split('-')[0]);
  const m = x => Number(x.split('-')[1]);
  const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  const a = d.domestic_review, b = d.meeting_author, c = d.trial_unit;
  const f = d.first_author, l = d.long_author;
  const matching_trial_n = [a.n,b.n,c.n,f.n,l.n].every(n => n === 802);
  const randomized_counts_close = [f,l].every(t => t.randomized_arm_n.reduce((j,k) => j+k,0) === t.n)
    && same(f.randomized_arm_n,l.randomized_arm_n);
  const start_year_labels = [a.start_year,y(b.start_ym),c.start_year];
  const end_year_labels = [a.end_year,y(b.end_ym),c.end_year];
  const start_gap_year_labels = y(b.start_ym) - a.start_year;
  const meeting_month_index_difference = 12*(y(b.end_ym)-y(b.start_ym))+m(b.end_ym)-m(b.start_ym);
  const first_publication_controls = same(a.reported_2y_survival_pct,f.reported_2y_survival_pct)
    && same(a.reported_median_survival_months,f.reported_median_survival_months);
  if (!matching_trial_n || !randomized_counts_close || !first_publication_controls
    || start_year_labels[1] !== start_year_labels[2] || start_gap_year_labels !== 2
    || new Set(end_year_labels).size !== 1 || meeting_month_index_difference !== 75
    || same(b.reported_2y_survival_pct,f.reported_2y_survival_pct)) throw Error('Unexpected published labels');
  return {start_year_labels,end_year_labels,start_gap_year_labels,meeting_month_index_difference,
    matching_trial_n,randomized_counts_close,first_publication_controls,
    two_year_survival_pct:{meeting:b.reported_2y_survival_pct,first_publication:f.reported_2y_survival_pct},
    long_version:{median_followup_years:l.median_followup_years,five_year_survival_pct:l.reported_5y_survival_pct}};
}
const d = JSON.parse(fs.readFileSync(new URL('./evidence.json', import.meta.url), 'utf8'));
console.log(JSON.stringify(verify(d), null, 2));
