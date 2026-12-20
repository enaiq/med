'use strict';
const fs = require('node:fs');
const path = require('node:path');
const A = require('node:assert/strict');
const x = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const r = x.review, k = x.kuzmik, l = x.liu_2016;
const sum = a => a.reduce((t, v) => t + v, 0);
const f = k.modified_one_factor_cfa, m = k.invariance;
const fRatio = f.chi_square / f.df;
const rmsea = Math.sqrt(Math.max(0, (fRatio - 1) / (k.printed_sample_n - 1)));
const delta = m.metric.chi_square - m.configural.chi_square;
const deltaDf = m.metric.df - m.configural.df;
function upperChiSquare7(c) {
  const gamma3point5 = 15 * Math.sqrt(Math.PI) / 8;
  const density = y => y ** 2.5 * Math.exp(-y) / gamma3point5;
  const x0 = c / 2, h = 64 / 8192;
  let acc = density(x0) + density(x0 + 8192 * h);
  for (let i = 1; i < 8192; ++i) acc += (i % 2 ? 4 : 2) * density(x0 + i * h);
  return acc * h / 3;
}
A.equal(deltaDf, 7);
const deltaP = upperChiSquare7(delta);
const printedPartHalf = 0.5 * 10 ** -l.share_percent_decimal_places;
const alphaHalf = 0.5 * 10 ** -l.alpha_decimal_places;
const nItem = l.scale_item_count_from_2026_review;
const pcaLower = alpha => 100 / (nItem - (nItem - 1) * alpha);
const pcb = pcaLower(l.alpha - alphaHalf);
const cfaMismatch = k.methods_cfa_reported !== r.kuzmik.section3_3_cfa_reported_according_to_review;
const fullFromTitles = r.selection.screened - r.selection.titles_excluded;
const includedFromFull = r.selection.full_texts - sum(r.selection.full_text_exclusion_groups);
const includedFromLang = sum([r.selection.chinese_journals, r.selection.chinese_dissertations, r.selection.english_studies]);
const out = {
  review_to_original: {
    cfa_role_differs: cfaMismatch,
    review_sample_n_inferred_from_t_df: r.kuzmik.table1_inferred_n,
    naive_one_predictor_n_from_t_df: r.kuzmik.table1_printed_regression_t_df + 2,
    source_declared_sample_n: k.printed_sample_n,
    source_table4_two_group_sum: sum(k.table4_subgroups),
    source_table5_caption_n: k.table5_caption_n,
    source_regressions_adjusted: k.adjusted_regression,
    difference_in_n: k.printed_sample_n - r.kuzmik.table1_inferred_n
  },
  positive_controls: {
    one_factor_cfa_ratio: fRatio,
    ordinary_rmsea_at_declared_n: rmsea,
    model_a_b_delta_chi_square: delta,
    model_a_b_delta_df: deltaDf,
    model_a_b_regular_chi_square_p: deltaP,
    review_full_texts_from_title_flow: fullFromTitles,
    review_included_from_full_text_flow: includedFromFull,
    review_included_from_language_and_source_type: includedFromLang
  },
  conditional_lattice_free_bound: {
    same_matrix_ordinary_alpha_pca_required: true,
    percent_ordinary_lower_at_printed_alpha: pcaLower(l.alpha),
    lower_bounds_through_alpha_rounding_endpoints_percent: [pcb, pcaLower(l.alpha + alphaHalf)],
    printed_percent_rounding_open_upper_covered: [l.one_factor_share_percent - printedPartHalf, l.one_factor_share_percent + printedPartHalf],
    minimum_gap_in_percentage_points: pcb - (l.one_factor_share_percent + printedPartHalf)
  }
};
A.equal(cfaMismatch, true);
A.equal(sum(k.table4_subgroups), k.printed_sample_n);
A.equal(k.table5_caption_n, k.printed_sample_n);
A.equal(k.adjusted_regression, true);
A.equal(k.printed_sample_n - r.kuzmik.table1_inferred_n, 3);
A.equal(+fRatio.toFixed(3), f.printed_chi_square_over_df);
A.equal(+rmsea.toFixed(3), f.printed_rmsea);
A.equal(+delta.toFixed(2), m.printed_delta_chi);
A.equal(deltaDf, m.printed_delta_df);
A.equal(+deltaP.toFixed(3), m.printed_p);
A.equal(fullFromTitles, r.selection.full_texts);
A.equal(includedFromFull, r.selection.included);
A.equal(includedFromLang, r.selection.included);
A.ok(out.conditional_lattice_free_bound.minimum_gap_in_percentage_points > 3.77);
process.stdout.write(JSON.stringify(out, null, 2) + '\n');
