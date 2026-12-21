// R217, use public group totals only. node verify.mjs | cmp - results.json
"use strict";
const N=18, regions=[
 {label:"cervical", examined:13, flagged:6},
 {label:"thoracic", examined:8, flagged:2},
 {label:"lumbar", examined:7, flagged:1},
 {label:"head", examined:13, flagged:5},
];
const time=[7,8,2], shown=341;
const roundFits=(a,n,b=shown)=>2000*a>=(2*b-1)*n&&2000*a<(2*b+1)*n;
const truncFits=(a,n,b=shown)=>1000*a>=b*n&&1000*a<(b+1)*n;
function candidates(limit,criterion){
 const x=[];
 for(let n=1;n<=limit;n++)for(let a=0;a<=n;a++)if(criterion(a,n))x.push({count:a,n});
 return x;
}
function findMin(criterion){
 for(let n=1;n<=1000;n++)for(let a=0;a<=n;a++)if(criterion(a,n))return {count:a,n};
 throw Error("minimum out of search range");
}
function atNearestGrid(limit){
 let lower=0,upper=1;
 for(let n=1;n<=limit;n++)for(let a=0;a<=n;a++){
  const p=a/n;
  if(p<.341 && p>lower)lower=p;
  if(p>.341 && p<upper)upper=p;
 }
 return [100*lower,100*upper];
}
const fmt=x=>Number(x.toFixed(9));
function clusterStats(s){
 const e=s.reduce((p,r)=>p+r.examined,0), f=s.reduce((p,r)=>p+r.flagged,0);
 return {region_opportunities:e, region_flag_counts:f, pooled_opportunity_percentage:fmt(100*f/e),
 ordinary_one_decimal_pct:Number((100*f/e).toFixed(1)), least_repeat_region_opportunities:e-N,
 number_people_with_multiple_regions_lower_bound_if_one_site_slot_per_person:Math.ceil((e-N)/(s.length-1)),
 distinct_positive_people_bounds_if_same_adult_population:[Math.max(...s.map(r=>r.flagged)),Math.min(N,f)]};
}
const combined=clusterStats(regions), spine=clusterStats(regions.slice(0,3));
const res={
 paper:"10.13481/j.1671-587x.20180421",
 sample:{adults:N,ages_years:[32,70],sex_counts:[11,7],electrophysiology_positive:15,electrophysiology_examined:15},
 published_locus_rate_pct:34.1, regions:regions.map(r=>({...r, recomputed_percentage:fmt(100*r.flagged/r.examined)})),
 enumerated_unit_check:{
  same_person_denominator_candidates_when_nearest:candidates(N,roundFits),
  same_person_denominator_candidates_when_uniform_truncation:candidates(N,truncFits),
  nearest_sides_to_printed_person_rate_as_percent:atNearestGrid(N).map(fmt),
  minimum_denominator_nearest:findMin(roundFits), minimum_denominator_uniform_truncation:findMin(truncFits)
 },
 all_regions:combined, spine_only:spine,
 onset_period_counts:{published_bands:time, sum:time.reduce((a,b)=>a+b,0), total:N, excess_total_over_band_sum:N-time.reduce((a,b)=>a+b,0)}
};
if(res.enumerated_unit_check.same_person_denominator_candidates_when_nearest.length!==0||
res.enumerated_unit_check.same_person_denominator_candidates_when_uniform_truncation.length!==0||
res.enumerated_unit_check.minimum_denominator_nearest.n!==41||res.enumerated_unit_check.minimum_denominator_uniform_truncation.n!==41||
combined.region_opportunities!==41||combined.region_flag_counts!==14||spine.region_opportunities!==28||spine.region_flag_counts!==9||
res.onset_period_counts.sum!==17) throw Error("Reproduction failure");
console.log(JSON.stringify(res,null,2));
