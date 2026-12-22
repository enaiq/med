// Public aggregate denominators and the two printed citation mappings.
const wux={hospitals:1313,total_inpatients:786028,total_hospital_infection_cases:25273,printed_percent:3.22};
const national={
  development:{n:8820,published_percent:11.4},
  internal_validation:{n:5882,published_percent:11.3},
  external_validation:{n:3037,published_percent:7.3}
};
const countsRatio=100*wux.total_hospital_infection_cases/wux.total_inpatients;
const result={
  against_two_consensus_records:{
    same_printed_estimates:{incident_SAP_percent:35.97,"30_day_death_fold":3},
    mapping_by_consensus_doi:{
      "10.3760/cma.j.issn.1671-0282.2019.12.004":{"12":"Wu et al. 2014","13":"Jin et al. 2017"},
      "10.3969/j.issn.1002-1949.2019.12.002":{"12":"Xu, Li, Song 2008","13":"Katzan et al. 2003"}
    }
  },
  wu_2014:{...wux,calculated_overall_point_prevalence_percent:countsRatio,rounded_calculated_percent:Number(countsRatio.toFixed(2))},
  katzan_2003_reported_not_recomputed:{final_n:11286,outcome_days:30,adjusted_RR:2.99,CI_95:[2.44,3.66],adjusted_RR_rounded_to_integer:Math.round(2.99)},
  ji_2013_individual_published_groups:national
};
console.log(JSON.stringify(result,null,2));
