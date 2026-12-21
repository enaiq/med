const rnd=(num,d=6)=>Number(num.toFixed(d));
const pct=(k,n,d=6)=>rnd(100*k/n,d);
const possible=(k,p,max)=>Array.from({length:max},(_,i)=>i+1)
    .filter(n=>k<=n&&(2*p-1)*n<=2000*k&&2000*k<(2*p+1)*n);
const actual={symptomatic:23,asymptomatic:14};
const asCited={symptomatic:14,asymptomatic:23};
const se=actual.symptomatic+actual.asymptomatic;
const out={
  zeng:{
    publication_fields:{
      pd_life_quality_text:[34.4,28.1], pd_life_quality_table:[34.4,25.4],
      pd_non_motor_text_and_table:[33.3,28.1],
      pd_hy_text:[2,2,3], pd_hy_table:[2,1,2], pd_classical_oh_hy_table:[2,2,3]
    },
    group_counts:{ pd:188, msa:67, cohort_total:188+67,pd_classical_oh:13,msa_classical_oh:33 },
    education_n_sum:34+57+97, education_percent_given_188:[34,57,97].map(k=>pct(k,188,1)),
    published_low_education_percent:17.6,
    denominator_candidates_for_34_17_6_within_255:possible(34,176,255),
    hypertension_diabetes_n:[66,34],
    hypertension_diabetes_published_percent:[35.5,18.3],
    hypertension_diabetes_percent_given_188:[66,34].map(k=>pct(k,188,1)),
    hypertension_diabetes_percent_given_186:[66,34].map(k=>pct(k,186,1)),
    candidate_denominators_within_188:[possible(66,355,188),possible(34,183,188)]
  },
  merola_citation:{
    citation_labels_and_n:{kind:"nOH",...asCited,comparison:84},
    source_labels_and_n:{kind:"OH+",...actual,comparison_from_121_minus_37:121-se},
    oh_positive:{count:se,total:121,percent_one_decimal:pct(se,121,1)},
    source_symptom_percent_one_decimal:[pct(actual.symptomatic,se,1),pct(actual.asymptomatic,se,1)]
  },
  claassen:{
    adult_patient_respondents:363, caregiver_respondents:128,
    patients_formal_oh_or_noh_sum:27+102,
    caregiver_formal_oh_or_noh_count:20,
    formal_patient_percent:pct(27+102,363), formal_caregiver_percent:pct(20,128),
    formal_patient_percent_nearest_integer:pct(27+102,363,0),
    formal_caregiver_percent_nearest_integer:pct(20,128,0),
    adverse_daily_function_reported_percent:[87,95]
  }
};
if(out.zeng.education_n_sum!==188 || out.zeng.denominator_candidates_for_34_17_6_within_255.join()!=="193"
   || out.zeng.candidate_denominators_within_188.some(a=>a.join()!=="186")
   || se!==37 || actual.symptomatic!==asCited.asymptomatic || actual.asymptomatic!==asCited.symptomatic
   || out.claassen.formal_patient_percent_nearest_integer!==36 || out.claassen.formal_caregiver_percent_nearest_integer!==16) {
  throw new Error("Publication arithmetic did not reproduce");
}
console.log(JSON.stringify(out,null,2));
