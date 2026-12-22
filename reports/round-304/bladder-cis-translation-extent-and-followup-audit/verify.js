"use strict";
// Reproduce from the published group-level labels and counts only.
const n=185;
const historyCounts=[62,60,63];
const translationExtent={limited:75,extensive:63};
const originalExtent={limited:75,extensive:64};
const followup={translation_label:"平均",original_label:"median",center_months_in_both:37.5,range_months_in_both:[4,95]};
const percent1=(a,b)=>Number((100*a/b).toFixed(1));
const sum=a=>a.reduce((a,b)=>a+b,0);
const output={
  cited_total:n,
  history_roles:{primary:historyCounts[0],concomitant:historyCounts[1],secondary:historyCounts[2],sum:sum(historyCounts),rates_percent:historyCounts.map(k=>percent1(k,n))},
  extent_roles:{
    translation_counts:translationExtent,
    translation_two_reported_counts_sum:sum(Object.values(translationExtent)),
    original_counts:originalExtent,
    original_two_reported_counts_sum:sum(Object.values(originalExtent)),
    original_count_rates_percent:{limited:percent1(originalExtent.limited,n),extensive:percent1(originalExtent.extensive,n)},
    translated_extensive_count_over_parent_percent:percent1(translationExtent.extensive,n),
    extensive_count_difference_original_minus_translation:originalExtent.extensive-translationExtent.extensive
  },
  followup_role:followup,
  domestic_nesting_control:{published_total:164,published_T1:159,published_isolated_CIS:5,aggregate_sum:159+5}
};
if(sum(historyCounts)!==n||
   output.extent_roles.original_count_rates_percent.extensive!==34.6||
   output.extent_roles.original_count_rates_percent.limited!==40.5||
   output.extent_roles.extensive_count_difference_original_minus_translation!==1||
   output.domestic_nesting_control.aggregate_sum!==164) throw Error("Mismatch in public anchor checks.");
console.log(JSON.stringify(output,null,2));
