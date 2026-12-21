// Verify using printed group totals only. Run offline: node verify.mjs
function requireThat(c,m){if(!c)throw Error(m);}
const pct=(a,b,k=2)=>(100*a/b).toFixed(k);
const sum=a=>a.reduce((s,x)=>s+x,0);
function denForPct2(n, digits, max){
 const out=[];
 for(let b=n;b<=max;b++){
  if((2*digits-1)*b<=20000*n && 20000*n<(2*digits+1)*b)out.push(b);
 }
 return out;
}
function normalTwoSided(z){
 const x=Math.abs(z)/Math.sqrt(2);
 let f=x,s=x;
 for(let k=1;k<75;k++){f*=-x*x/k;s+=f/(2*k+1);}
 return 1-2*s/Math.sqrt(Math.PI);
}
function table(a,an,b,bn){
 const c=an-a,d=bn-b,t=a+b,not=c+d,n=an+bn;
 const chi=n*(a*d-b*c)**2/(an*bn*t*not);
 return {cases:[a,b],totals:[an,bn],group_percent:[pct(a,an),pct(b,bn)],
   ordinary_Pearson_chi_square:chi,ordinary_Pearson_p_1df:normalTwoSided(Math.sqrt(chi))};
}
const enrollment={initial:252,other_causes:27,lost_to_followup_after_diagnosis:47,
 analyzed:178,non_obese:82,obese:96};
requireThat(enrollment.initial-enrollment.other_causes-enrollment.lost_to_followup_after_diagnosis===enrollment.analyzed,
 "Enrollment arithmetic");
requireThat(enrollment.non_obese+enrollment.obese===enrollment.analyzed,"Subgroups arithmetic");
const misdiagnosis={
 printed_all_count:30, printed_all_percent:"36.59",
 type_counts:[17,8,5],
 subgroup:table(18,82,12,96),
 all_analyzed_percent:pct(30,178), if_denominator_is_82:pct(30,82),
 compatible_denominators_for_printed_percent_up_to_first_screened:denForPct2(30,3659,252)};
requireThat(sum(misdiagnosis.type_counts)===30 && sum(misdiagnosis.subgroup.cases)===30,"Count closure");
requireThat(JSON.stringify(misdiagnosis.compatible_denominators_for_printed_percent_up_to_first_screened)==="[82]","Denominator fingerprint");
requireThat(misdiagnosis.subgroup.ordinary_Pearson_p_1df.toFixed(3)==="0.093","Published subgroup positive control");

const eyes={
 non_obese_patients:82, decline_people_at_baseline:70, decline_eyes_at_baseline:135,
 labeled_group_total_eyes:184,labeled_group_decline_percent:"73.37",
 possible_maximum_eyes_for_82_people_in_same_single_visit:164,
 excess_count_vs_maximum:184-164,
 normal_decline_percent_if_divide_by_printed_eye_denominator:pct(135,184),
 illustrative_percent_if_all_164_eyes_evaluable:pct(135,164),
 affected_eyes_three_distinct_severity_classes:[32,26,77],
 percent_of_82_patients_with_decline:pct(70,82),
 candidate_denominator_for_printed_eye_percent_up_to_whole_cohort_eye_cap:denForPct2(135,7337,356)
};
requireThat(sum(eyes.affected_eyes_three_distinct_severity_classes)===135,"Severity sums");
requireThat(eyes.normal_decline_percent_if_divide_by_printed_eye_denominator===eyes.labeled_group_decline_percent,
  "Eye fraction publication precision");
const controls={
 positive_clinical_remission:table(50,82,78,96),
 positive_reported_imaging_sign_presence:table(48,82,70,96),
 hsu_papilledema: {recruited:102,evaluated:91,with_papilledema:57,
   percent_of_evaluated:pct(57,91,1),percent_of_all_if_same_denominator:pct(57,102,1)},
 hong_kong_three_site_public_abstract: {people:20,eyes:32,baseline_near_normal_eyes:25,
   final_near_normal_eyes:26,maximum_twice_people:40}
};
requireThat(controls.positive_clinical_remission.ordinary_Pearson_p_1df.toFixed(3)==="0.003" &&
 controls.positive_reported_imaging_sign_presence.ordinary_Pearson_p_1df.toFixed(3)==="0.043","Normal tests in independent groups");
console.log(JSON.stringify({enrollment,misdiagnosis,eyes,controls},null,2));
