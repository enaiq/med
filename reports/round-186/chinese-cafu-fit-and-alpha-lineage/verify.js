'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const cs=x.liu2026;
const n=cs.n_valid_questionnaires;
const rnd=x=>+x.toFixed(9);
const rm=(ratio,d)=>Math.sqrt(Math.max(0,(ratio-1)/d));
const chk=cs.rows.map(k=>({
 state:k.state,printed_chi_square_df_ratio:k.ratio,printed_RMSEA:k.rmsea,
 model_RMSEA_from_printed_ratio_at_n_302:rnd(rm(k.ratio,n-1)),
 model_RMSEA_as_ratio_varies_across_closed_rounding_bin:[rnd(rm(k.ratio-.0005,n-1)),rnd(rm(k.ratio+.0005,n-1))],
 ratio_meets_printed_greater_than_5:k.ratio>cs.published_chi2_per_df_threshold
}));
const res={
  liu2026_same_ordinary_estimator_conditional:{
    n,rows:chk,
    rmsea_lower_boundary_if_ratio_greater_than_5:rnd(rm(cs.published_chi2_per_df_threshold,n-1)),
    alternative_denominator_n_rmsea_lower_boundary:rnd(rm(cs.published_chi2_per_df_threshold,n)),
    largest_ratio_at_RMSEA_0_08:rnd(1+(n-1)*cs.published_rmsea_ideal_ceiling**2),
    largest_ratio_at_RMSEA_0_10:rnd(1+(n-1)*cs.published_rmsea_ordinary_ceiling**2)
  },
  gitlin2005_author_manuscript_printed_min_max:x.gitlin2005.displayed_extremes_and_alpha.map(k=>({
    component:k.component,printed_min:k.min,printed_max:k.max,printed_alpha:k.alpha,
    descending_in_print:k.min>k.max,mean_and_median_in_sorted_interval:
    [k.mean,k.median].every(x=>x>=Math.min(k.min,k.max)&&x<=Math.max(k.min,k.max))
  }))
};
assert.deepEqual(chk.map(x=>x.ratio_meets_printed_greater_than_5),[true,false]);
assert.deepEqual(chk.map(x=>+x.model_RMSEA_from_printed_ratio_at_n_302.toFixed(3)),[.127,.092]);
assert(res.liu2026_same_ordinary_estimator_conditional.rmsea_lower_boundary_if_ratio_greater_than_5>.10);
assert.deepEqual(res.gitlin2005_author_manuscript_printed_min_max.filter(r=>r.descending_in_print).map(r=>r.component),['IADL依赖','ADL依赖']);
assert(res.gitlin2005_author_manuscript_printed_min_max.every(x=>x.mean_and_median_in_sorted_interval));
process.stdout.write(JSON.stringify(res,null,2)+'\n');
