import {readFileSync} from "node:fs";

function verify(e) {
  const {beijing,shanxi,primary,conference_pre_gate:first,trial_sponsor,age_scope}=e.source;
  const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
  const total=primary.reported_arms.reduce((sum,n)=>sum+n,0);
  const initial_groups=primary.actual_randomized_group_labels;
  const r={
    cited_DOIs_equal_primary:beijing.cited_doi===primary.doi&&shanxi.cited_doi===primary.doi&&primary.doi===e.trial.doi,
    exact_R0_printed_pairs:{beijing:eq(beijing.reported_R0,primary.reported_R0),shanxi:eq(shanxi.reported_R0,primary.reported_R0),conference:eq(first.reported_R0,primary.reported_R0)},
    original_arms_sum:total,
    participant_counts_align:total===shanxi.reported_total&&total===primary.reported_total&&eq(beijing.sample,primary.reported_arms)&&eq(first.reported_arms,primary.reported_arms),
    populations_adult_min:age_scope.minimum_age,
    published_group_strings:{beijing:beijing.printed_group_summary,shanxi_grouped_in_report_order:shanxi.printed_group_summary_in_report_order,primary:initial_groups},
    sponsor_match:eq(trial_sponsor.reported_comparison,initial_groups)&&trial_sponsor.nct===e.trial.nct
  };
  if(!r.cited_DOIs_equal_primary||!r.participant_counts_align||!r.sponsor_match||!Object.values(r.exact_R0_printed_pairs).every(Boolean)||r.populations_adult_min<18) throw Error('inconsistent source transcription');
  return r;
}

const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
