'use strict';
const fs = require('node:fs');
const path = require('node:path');
const A = require('node:assert/strict');
const d = JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const c=d.original_chinese, a=d.lv2025, b=d.lv2026;
const qa=a.caregiving_duration, qb=b.caregiving_duration;
const shortA=qa.n_at_most_one_year, longA=qa.n_more_than_one_year, shortB=qb.n_1_to_5_months+qb.n_6_to_12_months, longB=qb.n_more_than_one_year;
const fiveA=[a.efcd.mean,a.efcd.sd,a.adks.mean,a.adks.sd,a.efcd_adks_reported_r];
const fiveB=[b.efcd.mean,b.efcd.sd,b.adks_abstract.mean,b.adks_abstract.sd,b.efcd_adks_reported_r];
const g=(x,y)=>Math.max(x[0],y[0])<=Math.min(x[1],y[1]);
const half=.5*10**(-b.score_rounding_dps);
const msum=b.efcd_domain_means.reduce((q,w)=>q+w,0);
const mband=[msum-b.efcd_domain_means.length*half,msum+b.efcd_domain_means.length*half];
const tband=[b.efcd.mean-half,b.efcd.mean+half];
const out={
  exact_common_published_fields:{
    same_cohort_size_label:a.n===b.n,
    same_recruitment_period_label:a.recruiting_period===b.recruiting_period,
    exact_score_summary_matches:fiveA.map((v,i)=>v===fiveB[i]),
    distinct_stated_settings:a.place!==b.place,
    distinct_stated_ethics_codes:a.ethics!==b.ethics
  },
  duration_at_common_one_year_boundary:{
    printed_aggregate_duration_labels_only:true,
    two_partitions_A_B:[[shortA,longA],[shortB,longB]],
    totals:[shortA+longA,shortB+longB],
    absolute_difference_in_more_than_one_year_count:Math.abs(longA-longB),
    upper_bound_same_fixed_records_under_common_definition:Math.min(shortA,shortB)+Math.min(longA,longB)
  },
  adks_2026:{
    range:b.adks_defined_range, abstract_mean:b.adks_abstract.mean,results_text_mean:b.adks_results_text.mean,printed_mean_minus_score_range_max:b.adks_results_text.mean-b.adks_defined_range[1]
  },
  translation_dates:{official_cn_year:c.paper_year,cited_years:[a.reference_year,b.reference_year],methods_years:[a.text_translation_year,b.text_translation_year]},
  positive_controls:{
    rmsea_if_conventional_formula_at_public_n:Math.sqrt((c.chi_square_over_df-1)/(c.n-1)),
    four_domain_means_sum:msum,
    four_domain_means_rounded_band:mband,efcd_total_mean_rounded_band:tband,bands_overlap:g(mband,tband)
  }
};
A.equal(fiveA.filter((v,i)=>v===fiveB[i]).length,5);
A.equal(shortA+longA,a.n);A.equal(shortB+longB,b.n);
A.equal(Math.min(shortA,shortB)+Math.min(longA,longB),265);
A.equal(out.adks_2026.printed_mean_minus_score_range_max,36);
A.equal(a.reference_year,c.paper_year);A.equal(b.reference_year,c.paper_year);
A.ok(a.text_translation_year!==c.paper_year&&b.text_translation_year!==c.paper_year);
A.equal(+out.positive_controls.rmsea_if_conventional_formula_at_public_n.toFixed(3),c.reported_rmsea);
A.ok(out.positive_controls.bands_overlap);
process.stdout.write(JSON.stringify(out,null,2)+'\n');
