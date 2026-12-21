"use strict";
const fs=require("node:fs"), path=require("node:path");
const d=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const a=d.mainland, m=a.primary_model, g=a.group_counts;
const round=(x,k)=>Number(x.toFixed(k));
const r2=f=>m.p*f/(m.p*f+m.df_residual);
const n=m.p+1+m.df_residual, p=m.p, df=m.df_residual;
const full=r2(m.printed_f),adj=1-(1-full)*(n-1)/df;
const t=Math.abs(m.predictor_t),t2=t*t;
const added=t2*(1-full)/df, partial=t2/(t2+df),reduced=full-added;
const flo=r2(m.printed_f-.0005),fhi=r2(m.printed_f+.0005);
const tlo=(t-.0005)**2,thi=(t+.0005)**2;
const addedWindow=[tlo*(1-fhi)/df,thi*(1-flo)/df];
const partialWindow=[tlo/(tlo+df),thi/(thi+df)];
const out={
  main_model:{inferred_n:n,printed_group_n:a.adults.n,number_of_model_predictors:p,
    observed_F:m.printed_f,t_squared:round(t2,12),
    all_predictors_R:round(Math.sqrt(full),12),
    all_predictors_R2:round(full,12),all_predictors_adjusted_R2:round(adj,12),
    SC_CFS_increment_to_unadjusted_R2:round(added,12),
    SC_CFS_increment_rounding_window:addedWindow.map(x=>round(x,12)),
    SC_CFS_partial_R2:round(partial,12),SC_CFS_partial_R2_rounding_window:partialWindow.map(x=>round(x,12)),
    other_covariates_reduced_model_R2:round(reduced,12),
    full_model_metrics_match_after_rounding:round(Math.sqrt(full),3)===m.printed_r&&
      round(full,3)===m.printed_r2&&round(adj,3)===m.printed_r2_adjusted},
  rating_structure:{published_levels:a.ordinary_cfs.n_levels,
    planned_n_from_printed_item_rule:a.publication.planned_per_item*a.publication.n_items_wording,
    one_summary_score_item_count:1,
    alpha_prefactor_denominator_at_one_item:1-1,
    mutually_exclusive_category_indicator_sum:1,
    between_observation_variance_of_such_indicator_sum:0},
  counts:{female_percent:round(100*a.adults.female/n,6),
    retested_percent:round(100*a.adults.retested/n,6),
    cfs_at_least_five_percent:round(100*g.equal_or_above_five/n,6)},
  taipei:{effective_group_sizes:[d.taipei.n,d.taipei.inter_rater_n,d.taipei.fried_n,d.taipei.fi_cga_n],
    last_category_levels_found_only_in_methods:d.taipei.observed_no_grades.filter(i=>i>d.taipei.cfs_categories_by_table3[2][1]&&i<=d.taipei.cfs_categories_by_methods[2][1])}
};
if(!out.main_model.full_model_metrics_match_after_rounding||out.main_model.inferred_n!==a.adults.n||
  !(addedWindow[1]<m.printed_r2_adjusted-.0005)||
  out.rating_structure.planned_n_from_printed_item_rule!==a.publication.internal_consistency_target_n||
  round(out.counts.retested_percent,1)!==g.retested_percentage||
  round(out.counts.female_percent,1)!==g.female_percentage||
  round(out.counts.cfs_at_least_five_percent,1)!==g.at_least_five_percentage||
  out.taipei.last_category_levels_found_only_in_methods.join(",")!=="8,9")
  throw new Error("reported checks did not reproduce");
console.log(JSON.stringify(out,null,2));
