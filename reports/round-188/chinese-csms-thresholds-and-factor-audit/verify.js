'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const v=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const s=v.sharif2023,t=s.table3,n=s.n_cfa,p=v.he2025.n_items;
const round=x=>+x.toFixed(12);
const half=s=>.5*10**-(s.split('.')[1]?.length??0);
const edges=s=>[+s-half(s),+s+half(s)];
const overlap=(a,b)=>Math.max(a[0],b[0])<=Math.min(a[1],b[1]);
const sums=[0,1].map(i=>s.factor_percent.map(p=>edges(p)[i]).reduce((a,b)=>a+b));
const chi=edges(t.chi_square),df=t.df;
const rm=(c,n)=>Math.sqrt(Math.max(0,c/df-1)/(n-1));
const rmBoth=chi.map(x=>rm(x,n)),printedRM=edges(t.rmsea);
const possible=[];
for(let nc=2;nc<=400;nc++)if(overlap(printedRM,chi.map(x=>rm(x,nc))))possible.push(nc);
const dfnull=p*(p-1)/2;
const hw=edges(s.htmt);
const res={
  variance_percent:{
    displayed_two_components_added:round(s.factor_percent.map(Number).reduce((a,b)=>a+b)),
    rounded_component_sum_range:sums.map(round),
    results_total_compatible:overlap(sums,edges(s.results_total_percent)),
    discussion_total_rounding_range:edges(s.discussion_total_percent).map(round),
    discussion_total_compatible:overlap(sums,edges(s.discussion_total_percent))
  },
  discriminant_validity:{
    HTMT_rounding_range:hw.map(round),
    method_fixed_HTMT_threshold:+s.htmt_method_cutoff,
    HTMT_rounding_bin_is_strictly_below_threshold:hw[1]<+s.htmt_method_cutoff,
    table4_AVE_MSV_separate_rule:s.table4_AVE.map((x,i)=>({factor:i+1,AVE_gt_point_five:x>.5,CR_gt_AVE:s.table4_CR[i]>x,MSV_lt_AVE:s.table4_MSV[i]<x}))
  },
  original_confirmatory_model_same_unscaled_statistic_condition:{
    n,chi_square_over_df_from_center:round(+t.chi_square/df),
    ordinary_point_RMSEA_at_225:round(rm(+t.chi_square,n)),
    ordinary_RMSEA_range_allowing_chi_square_rounding_at_225:rmBoth.map(round),
    printed_RMSEA_rounding_range:printedRM.map(round),
    compatible_ordinary_n_values_at_unchanged_df:possible,
    conditional_independence_df_for_8_indicators:dfnull,
    positive_check_PNFI_at_printed_center:round(+t.nfi*df/dfnull),
    positive_check_PCFI_at_printed_center:round(+t.cfi*df/dfnull)
  },
  other_published_rules:{
    formula_CV_at_efa_n_210:round(s.printed_cv_numerator/Math.sqrt(s.n_efa-2)),
    mean_inter_item_correlations_above_printed_method_upper_cutoff:s.table4_aic.map(x=>edges(x)[0]>s.ordinary_method_aic_range[1]),
    two_alpha_citation_exact_match_as_numbers:v.he2025.original_alphas_as_cited.every((x,i)=>+x===+s.table4_alpha[i])
  }
};
assert(res.variance_percent.results_total_compatible&&!res.variance_percent.discussion_total_compatible);
assert(res.discriminant_validity.HTMT_rounding_bin_is_strictly_below_threshold);
assert(!overlap(printedRM,rmBoth));
assert.equal((+t.chi_square/df).toFixed(3),t.chi_square_div_df);
assert(res.other_published_rules.two_alpha_citation_exact_match_as_numbers);
process.stdout.write(JSON.stringify(res,null,2)+'\n');
