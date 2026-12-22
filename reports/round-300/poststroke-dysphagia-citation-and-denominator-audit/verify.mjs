const ratio = (n,d,precision) => ({n,d,percent: +(100*n/d).toFixed(8),display: (100*n/d).toFixed(precision)});
const result = {
  jin_citation_readback: {
    citation_acute_pct: 46.3, cited_acute_pct: 46.3,
    citation_recovery_phase_pct: 59.0, cited_recovery_phase_pct: 56.9,
    printed_recovery_phase_gap_pp: +(59.0-56.9).toFixed(1)
  },
  jin_two_week_outcome_among_enrolled_dysphagia_patients: {
    outcome_counts: [206,335], enrolled: 541, recovered: ratio(206,541,2),
    other: ratio(335,541,2), counts_close: 206+335===541
  },
  zhang_prevalence_within_admitted_stroke_sample: ratio(2306,5363,1),
  li_prevalence_within_all_selected_survey_groups: ratio(2363,6102,1),
  li_published_stroke_phase_rates_pct: {acute: 46.3, convalescent: 56.9},
  zhang_phase_control: {
    phase_counts_among_dysphagia_patients: {acute: 366, subacute: 1577, chronic: 363},
    counts_close: 366+1577+363===2306,
    subacute_share_of_dysphagia_patients: ratio(1577,2306,1),
    within_phase_published_prevalence_pct: {acute: 44.7, subacute: 46.2, chronic: 32.2}
  }
};
console.log(JSON.stringify(result,null,2));
