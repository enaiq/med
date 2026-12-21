"use strict";
const fs=require("node:fs");
const path=require("node:path");
const d=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {timeline:t,complete_unweighted_level_sum:s,published_fingerprint:f,positive_checks:p}=d;
const dates=(a,b)=>Math.round((Date.parse(b)-Date.parse(a))/86400000);
const distribution=new Map([[0,1]]);
for(let i=0;i<s.domains;i++){
  const next=new Map();
  for(const [sum,count] of distribution) for(const k of s.allowed_dimension_codes) next.set(sum+k,(next.get(sum+k)||0)+count);
  distribution.clear();for(const [k,v] of next) distribution.set(k,v);
}
const sums=[...distribution.keys()].sort((a,b)=>a-b);
const uniqueFemaleCounts=[];
for(let k=0;k<=f.jin_hqlo_results.n;k++){
  if(Math.round(1000*k/f.jin_hqlo_results.n)===Math.round(10*f.jin_hqlo_results.female_pct))uniqueFemaleCounts.push(k);
}
const out={
 timeline:{persian_to_xu_received_days:dates(t.persian_published,t.xu_received),persian_to_xu_published_days:dates(t.persian_published,t.xu_published)},
 complete_unweighted_lss:{all_possible_profiles:[...distribution.values()].reduce((a,b)=>a+b,0),attainable_distinct_totals:sums.length,min:sums[0],max:sums.at(-1),jin_qlr_abstract_min_compatible:distribution.has(s.jin_qlr_abstract_range[0]),jin_hqlo_methods_endpoints_compatible:s.jin_hqlo_methods_range.every(v=>distribution.has(v)),xu_reported_endpoints_compatible:s.xu_published_range.every(v=>distribution.has(v))},
 fingerprint:{same_fields:Object.keys(f.jin_qlr_abstract).filter(k=>f.jin_qlr_abstract[k]===f.jin_hqlo_results[k]),compared_fields:Object.keys(f.jin_qlr_abstract).length,female_percent_integer_numerator_candidates:uniqueFemaleCounts},
 positive_checks:{jin_hqlo_analytic_n_from_flow:p.jin_hqlo_returned_n-p.excluded_incomplete-p.excluded_formal,jin_hqlo_return_pct:p.jin_hqlo_returned_n/p.jin_hqlo_initial_n*100,xu_retest_over_original_pct:p.xu_retest_unchanged_n/t.xu_validation_n*100,xu_best_profile_pct:p.xu_best_profile_n/t.xu_validation_n*100}
};console.log(JSON.stringify(out,null,2));
