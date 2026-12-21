// R243: ordinary count checks on formally printed group aggregates.
const pct=(k,n)=>100*k/n;
const inTenthPct=(k,n,t)=>2000*k >= (2*t-1)*n && 2000*k < (2*t+1)*n;
const n=48,k=39,t=792;
const options=(min,max,test)=>Array.from({length:max-min+1},(_,i)=>i+min).filter(test);
const y={
  Chinese_reference_scope:{
    reference_number:2,printed_incidence_label:"约百万分之一",selected_series_n:11,
    classified_n:8+3,source_population_or_observed_person_time_reported_in_abstract:false
  },
  Johns_Hopkins_SPS_plus:{
    phenotype_n:n,device_printed_n:k,printed_pct:t/10,computed_pct:pct(k,n),
    candidate_counts_if_same_48:options(0,n,j=>inTenthPct(j,n,t)),
    candidate_denominators_if_39_up_to_cohort_227:options(k,227,d=>inTenthPct(k,d,t)),
    analytic_possible_denominator_interval_open_closed:[2000*k/(2*t+1),2000*k/(2*t-1)],
    stand_alone_denominator_neighbor_49_pct:pct(k,49),
    stand_alone_denominator_neighbor_50_pct:pct(k,50)
  },
  positive_controls:{
    summed_phenotype_n:154+48+16+9,
    classic_pct:pct(106,154),classic_matches_one_decimal_68_8:inTenthPct(106,154,688),
    misdiagnosis_pct:pct(139,227),misdiagnosis_matches_one_decimal_61_2:inTenthPct(139,227,612)
  }
};
if(y.Johns_Hopkins_SPS_plus.candidate_counts_if_same_48.join()!=38 || y.Johns_Hopkins_SPS_plus.candidate_denominators_if_39_up_to_cohort_227.length || !y.positive_controls.classic_matches_one_decimal_68_8 || !y.positive_controls.misdiagnosis_matches_one_decimal_61_2)throw Error('check');
console.log(JSON.stringify(y,null,2));
