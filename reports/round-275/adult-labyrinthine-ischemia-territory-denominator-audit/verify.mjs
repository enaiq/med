// R275: exact nearest rounding with the printed aggregate denominators.
const sum=a=>a.reduce((s,x)=>s+x,0);
const pct=(x,n)=>100*x/n;
function roundPct(x,n,d) {
  const scale=10n**BigInt(d);
  const slice=(200n*BigInt(x)*scale+BigInt(n))/(2n*BigInt(n));
  const v=slice.toString().padStart(d+1,"0");
  return d ? v.slice(0,-d)+"."+v.slice(-d) : v;
}
function compatible(x,upper,d,printed) {
  return Array.from({length:upper-x+1},(_,k)=>x+k).filter(n=>roundPct(x,n,d)===printed);
}
const tiantan={
  source_admissions:1882,adult_stroke_cases:30,case_enrollment_percent:pct(30,1882),case_enrollment_percent_2:roundPct(30,1882,2),
  table2:{
    control:{count:15,column_n:120,printed_pct:"45.50",recomputed_pct_2:roundPct(15,120,2)},
    case:{count:18,column_n:30,printed_pct:"60.00",recomputed_pct_2:roundPct(18,30,2)},
    total:{count:33,column_n:150,printed_pct:"22.00",recomputed_pct_2:roundPct(33,150,2)},
    possibility_for_control_print:{other_denominator:33,pct:pct(15,33),two_dp:roundPct(15,33,2),one_dp_padded:roundPct(15,33,1)+"0",
      candidate_two_dp_n_15_to_150:compatible(15,150,2,"45.50"),candidate_one_dp_padded_n_15_to_150:compatible(15,150,1,"45.5")}
  },
  table3:{case_partition_names:["posterior","anterior","border zone"],case_partition_counts:[24,4,2],posterior_middle_components:[8,11],posterior_middle_sum:sum([8,11]),case_partition_sum:sum([24,4,2])}
};
const south_korea={published_screening_frame_label:"AICA diagnosis",screening_frame_n:184,
  included_label:"concurrent non-AICA territory lesions",included_adult_age_range_years:[38,76],included_n:10,symptom_class_counts:[6,3,1],symptom_class_total:sum([6,3,1])};
const review={published_6_source_aica_total:46,published_reference_52:"10.3389/fneur.2023.1293102",territory_unreported_row_count:31,territory_unreported_row_references:[52,57]};
if (tiantan.table2.case.recomputed_pct_2!==tiantan.table2.case.printed_pct||tiantan.table2.total.recomputed_pct_2!==tiantan.table2.total.printed_pct
 || tiantan.table3.case_partition_sum!==30 || south_korea.symptom_class_total!==10 || tiantan.table2.possibility_for_control_print.candidate_two_dp_n_15_to_150.length!==0)throw Error("Published aggregate cross-check changed");
console.log(JSON.stringify({tiantan,south_korea,review},null,2));
