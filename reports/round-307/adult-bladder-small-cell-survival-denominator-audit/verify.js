"use strict";

// Only published group-level counts are replayed; no duration is estimated.
const total=18, deaths=15, alive=3, pure=7;
const reportedMixedHundredths=6111;
const candidates=[];
for(let k=0;k<=total;k++){
  if((2*reportedMixedHundredths-1)*total<=20000*k &&
     20000*k<(2*reportedMixedHundredths+1)*total) candidates.push(k);
}
const output={
  cohort_size:total,
  age_range_years:[59,83],
  vital_status_at_publication:{alive,deaths,sum:alive+deaths},
  abstract_average_survival_months_as_printed:10.92,
  results_mean_survival_months_for_deceased_only:10.92,
  results_deceased_months_range:[2,38],
  published_overall_followup_labeled_mean_months:19.85,
  published_followup_range_months:[2,128],
  pathology_control:{
    published_pure_small_cell_count:pure,
    published_percent_for_combined_urothelial_component:61.11,
    possible_numerators_with_n18:candidates,
    sum_with_pure_for_unique_candidate:candidates.length===1?pure+candidates[0]:null
  }
};
if(deaths+alive!==total || candidates.length!==1 || pure+candidates[0]!==total)
  throw Error("Published group arithmetic did not close");
console.log(JSON.stringify(output,null,2));
