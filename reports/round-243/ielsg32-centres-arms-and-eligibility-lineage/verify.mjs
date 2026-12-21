import {readFileSync} from "node:fs";
function main(d){
 const t=d.trial,m=d.media,f=t.first,s=t.second;
 const n1=Object.values(f.arms), n2=Object.values(s.arms).map(a=>a.n);
 const sum=(a)=>a.reduce((x,y)=>x+y,0);
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const controls={
  first_counts_exact: eq(n1,m.induction_counts)&&sum(n1)===f.assessable_total&&f.assessable_total===m.analysis_population,
  second_counts_exact: eq(n2,m.consolidation_arm_counts)&&sum(n2)===s.randomized&&s.randomized===m.randomized_consolidation,
  post_induction_count_correct:s.after_induction_response_or_stability===m.after_induction_response_or_stability,
  original_centre_number_equals_news_country_number:f.centres===m.country_count_label,
  original_three_matches_own_methods:n1.length===m.induction_counts.length,
  original_eligibility_includes_stability:s.eligibility_groups.includes("stable disease")
 };
 if(!Object.values(controls).every(Boolean))throw new Error("printed correspondence failed");
 return {countries:{news_number:m.country_count_label,trial_centres:f.centres,trial_countries:f.countries.length,country_names:f.countries},
  first_randomization:{news_background_groups:m.induction_arm_count_label,number_of_groups:n1.length,group_counts:n1,assessable:sum(n1),eligible_enrolled:f.eligible_enrolled},
  second_randomization:{news_d_label:m.arm_d_label,original_d_label:s.arms.D.name,print_scope:d.consensus.printed_group_description,eligibility:s.eligibility_groups,count:sum(n2)},
  positive_controls:controls};
}
const d=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));console.log(JSON.stringify(main(d),null,2));
