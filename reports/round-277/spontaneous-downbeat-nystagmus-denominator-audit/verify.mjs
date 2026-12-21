// R277: exact integer nearest-tenth display; inputs are published aggregates only.
const pc=(a,b)=>100*a/b;
function nearest1(a,b){
  let z=(2000n*BigInt(a)+BigInt(b))/(2n*BigInt(b));
  return (Number(z)/10).toFixed(1);
}
const ns=(a,max,x)=>Array.from({length:max-a+1},(_,i)=>a+i).filter(n=>nearest1(a,n)===x);
const ks=(b,x)=>Array.from({length:b+1},(_,i)=>i).filter(k=>nearest1(k,b)===x);
const hb={
  screening_n:3471,total_n:54,mixed_age_years:[11,87],
  row:{printed:{positive:17,assessed:50,pct:"31.5"},assessed_pct:pc(17,50),assessed_display:nearest1(17,50),
    full_cohort_pct:pc(17,54),full_cohort_display:nearest1(17,54),compatible_denominators_from_17_to_54:ns(17,54,"31.5")},
  adult_peripheral:{n:12,age_years:[26,84],positive:3,pct:pc(3,12)},
  other_function:{positive:27,assessed:45,pct:pc(27,45)},
  cohort_partition:[12,16,26]
};
const kr={
  total_n:218,mixed_age_years:[15,92],
  printed_english_vascular_count:46,printed_korean_vascular_count:48,both_print_pct:"21.1",
  english_count_based_pct:pc(46,218),korean_count_based_pct:pc(48,218),
  english_display:nearest1(46,218),korean_display:nearest1(48,218),
  compatible_fixed_218_numerators:ks(218,"21.1"),compatible_denominators_for_count_48_up_to_218:ns(48,218,"21.1"),
  known_and_other:[162,56]
};
if (hb.row.assessed_display!=="34.0"||hb.row.full_cohort_display!=="31.5"||
  kr.english_display!=="21.1"||kr.korean_display!=="22.0"||
  kr.compatible_denominators_for_count_48_up_to_218.length!==0)throw new Error("aggregate check failed");
console.log(JSON.stringify({hebei:hb,korea:kr},null,2));
