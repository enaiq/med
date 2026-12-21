// Aggregate results only. Run offline with: node verify.mjs
const z=1.959963984540054;
function assert(b, s){if(!b) throw Error(s);}
function triples([id,hr,lo,hi]) {
 const h=Number(hr),l=Number(lo),u=Number(hi);
 const rad=[hr,lo,hi].map(s=>.5*10**(-(s.split(".")[1]?.length||0)));
 const [a,b,c]=rad, geom=Math.sqrt(l*u);
 const geomBounds=[Math.sqrt((l-b)*(u-c)),Math.sqrt((l+b)*(u+c))];
 const se=Math.log(u/l)/(2*z);
 const seBounds=[Math.log((u-c)/(l+b))/(2*z),Math.log((u+c)/(l-b))/(2*z)];
 return {id,printed:[hr,lo,hi],geometric_log_wald_center:geom,
   printed_center_rounding_interval:[h-a,h+a],log_wald_center_rounding_interval:geomBounds,
   ordinary_log_wald_centers_intersect:Math.max(h-a,geomBounds[0])<=Math.min(h+a,geomBounds[1]),
   se_implied_if_ordinary_log_wald_95:se,
   se_rounding_bounds:seBounds,
   minimum_events_for_se_even_at_most_generous_printing:Math.ceil(4/(seBounds[1]**2))};
}
const domestic = {
 clinical_group_counts:[48,8,8,6,6,4],
 mf_patients:48,mf_deaths:10,other_patients:32,other_deaths:8
};
domestic.groups_total=domestic.clinical_group_counts.reduce((a,b)=>a+b,0);
domestic.all_deaths=domestic.mf_deaths+domestic.other_deaths;
domestic.mf_and_other_crude_death_pct=[100*domestic.mf_deaths/domestic.mf_patients,100*domestic.other_deaths/domestic.other_patients];
domestic.abstract_four_rows=[
 ["MF_III_vs_IA","4.60","1.96","10.79"],
 ["MF_IV_vs_IA","31.28","4.35","86.26"],
 ["primary_cutaneous_extranodal_NKT_vs_MF","18.50","1.90","179.90"],
 ["primary_cutaneous_peripheral_T_NOS_vs_MF","8.76","1.11","68.94"]
].map(triples);
const bounds=[domestic.mf_deaths,domestic.all_deaths].map(D=>({D,
 min_se_for_unweighted_binary_cox:2/Math.sqrt(D),
 min_upper_lower_wald95_ratio:Math.exp(4*z/Math.sqrt(D))}));
const [three,four,nkt,nos]=domestic.abstract_four_rows;
assert(domestic.groups_total===80&&domestic.all_deaths===18,"Domestic published totals");
assert(three.se_rounding_bounds[1]<bounds[0].min_se_for_unweighted_binary_cox&&three.se_rounding_bounds[1]<bounds[1].min_se_for_unweighted_binary_cox,"Information bound");
assert(three.minimum_events_for_se_even_at_most_generous_printing===22,"Conditional necessary event count");
assert(three.ordinary_log_wald_centers_intersect&&!four.ordinary_log_wald_centers_intersect&&
 nkt.ordinary_log_wald_centers_intersect&&nos.ordinary_log_wald_centers_intersect,"Symmetric interval controls");
console.log(JSON.stringify({domestic,cohort_death_event_scenarios_for_stage_se:bounds},null,2));
