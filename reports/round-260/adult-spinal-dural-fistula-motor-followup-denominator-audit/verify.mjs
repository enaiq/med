const percent=(k,n,d=6)=>Number((100*k/n).toFixed(d));
const fixed=38,total=65,p=595;
const valid=(k,n)=>(2*p-1)*n<=2000*k&&2000*k<(2*p+1)*n;
const candidates=Array.from({length:total-fixed+1},(_,i)=>i+fixed).filter(n=>valid(fixed,n));
const out={
 principal:{count:fixed,printed_percent:59.5,overall_patient_n:total,lesion_count:68,age_range:[25,81],
  under_full_cohort_percent:percent(fixed,total),under_full_cohort_one_decimal:percent(fixed,total,1),
  bracketing_integer_denominators:[{n:64,percent:percent(fixed,64)},{n:63,percent:percent(fixed,63)}],
  real_denominator_range:{open_lower:3800/59.55,closed_upper:3800/59.45},
  matching_integer_denominators_at_most_65:candidates},
 internal_positive_controls:{
  field_n:[42,34,8,13],common_enrolled_patient_n:65,
  printed_percent:[64.6,52.3,12.3,20.0],
  calculated_percent_one_decimal:[42,34,8,13].map(k=>percent(k,65,1))
 }
};
if(candidates.length!==0||out.principal.under_full_cohort_one_decimal!==58.5
 ||out.internal_positive_controls.printed_percent.join()!==out.internal_positive_controls.calculated_percent_one_decimal.join())throw new Error("publication arithmetic failed");
console.log(JSON.stringify(out,null,2));
