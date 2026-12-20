'use strict';
const fs = require('node:fs');
const path = require('node:path');
const A = require('node:assert/strict');
const d = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const c = d.domestic_review, e = d.broad_review, z = d.domestic_application_2021;
const t = c.table1_c_ags, k = c.section3_3_c_ags, ags = e.c_ags, pgac = e.c_pgac;
const span = x => x.item_range.map(v => v * x.items);
const bound = ags.alpha_domain_range[0] + .5 * 10 ** -ags.alpha_display_decimals;
const canonical = (s,digits=9) => +s.toFixed(digits);
const knownSame = {
  shared_published_registration_text: c.declared_registration === e.declared_registration,
  c_ags_sample_total_matches: t.n === ags.n,
  c_ags_total_alpha_matches: c.table2_c_ags_alpha_total === ags.alpha_total,
  c_ags_table_item_count_matches: t.items === ags.items,
  c_ags_both_locations_seven_domains_match: t.domains === ags.domains && k.domains === ags.domains,
  c_ags_discussion_item_count_matches_c_pgac: k.items === pgac.items,
  c_ags_discussion_item_count_matches_c_ags: k.items === ags.items,
  c_ags_discussion_population_matches_broad_review: k.original_validation_population.replace('主要','') === ags.source_population,
  c_ags_table_population_matches_broad_review: t.population === ags.source_population
};
const classifications = {
  c_ags_caregiver_n: ags.n, c_pgac_patient_n: pgac.n,
  domestic_c_ags_item_count_table1: t.items,
  domestic_c_ags_item_count_section3_3: k.items, difference_items: k.items - t.items,
  broad_c_ags_calculated_score_range: span(ags), broad_c_pgac_calculated_score_range: span(pgac),
  c_ags_lowest_printed_domain_alpha: ags.alpha_domain_range[0],
  c_ags_lowest_domain_alpha_rounding_upper: canonical(bound),
  domestic_stated_alpha_floor: c.section2_3_4_all_domains_min_alpha,
  minimum_alpha_gap_with_rounding: canonical(c.section2_3_4_all_domains_min_alpha - bound),
  c_ags_evidence_reference_domestic: c.references12.source_type,
  china_dementia_application_2021_n: z.n
};
A.equal(knownSame.shared_published_registration_text, true);
A.equal(knownSame.c_ags_sample_total_matches, true);
A.equal(knownSame.c_ags_total_alpha_matches, true);
A.equal(knownSame.c_ags_table_item_count_matches, true);
A.equal(knownSame.c_ags_both_locations_seven_domains_match, true);
A.equal(knownSame.c_ags_discussion_item_count_matches_c_pgac, true);
A.equal(knownSame.c_ags_discussion_item_count_matches_c_ags, false);
A.equal(knownSame.c_ags_discussion_population_matches_broad_review, true);
A.equal(knownSame.c_ags_table_population_matches_broad_review, false);
A.deepEqual(span(ags), ags.overall_range); A.deepEqual(span(pgac), pgac.overall_range);
A.equal(classifications.difference_items,4);
A.equal(classifications.minimum_alpha_gap_with_rounding, .0805);
const flow={
  after_dedup_from_text: c.flow.identified-c.flow.duplicates_removed,
  full_text_scope_published: c.flow.remaining_after_primary_screen,
  scale_development_partition_recomputed: c.flow.original_development + c.flow.translated_adaptation
};
A.equal(flow.scale_development_partition_recomputed,c.flow.included);
process.stdout.write(JSON.stringify({matching_fields:knownSame,comparison:classifications,flow_positive_controls:flow},null,2)+'\n');
