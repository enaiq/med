import { readFileSync } from 'node:fs';
function audit(e) {
  const c=e.claims, f=e.comparison_fields;
  const ints=f.ahrq_tables.ttp_months.map(Math.round);
  return { body_lists_distinct_trial_ids:c.body_first.id!==c.body_second.id,
    abstract_subject_matches_first:c.abstract_subject===c.body_first.id,
    window_source_matches_second:c.primary_source_window_id===c.body_second.id,
    domestic_TTP_integer_months_match_AHRQ_half_up:ints.every((n,i)=>n===f.domestic.ttp_months[i]),
    AHRQ_table8_months_half_up:ints,
    domestic_TTP_p_matches_AHRQ_table8:f.domestic.ttp_p===f.ahrq_tables.ttp_p,
    domestic_RR_matches_AHRQ_table9:f.domestic.rr_pct.every((n,i)=>n===f.ahrq_tables.rr_pct[i]) && f.domestic.rr_p===f.ahrq_tables.rr_p,
    ahrq_TTP_column_denominator:f.ahrq_tables.ttp_n.reduce((a,b)=>a+b,0),
    ahrq_response_column_denominator:f.ahrq_tables.rr_n.reduce((a,b)=>a+b,0),
    distinct_versions:{cn:f.domestic.ttp_p, ahrq_table_8:f.ahrq_tables.ttp_p, author_2004_conference:f.author_2004_meeting.ttp_p}
  };
}
const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(audit(evidence),null,2)+'\n');
