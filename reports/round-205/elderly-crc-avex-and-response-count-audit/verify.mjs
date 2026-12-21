import { readFileSync } from "node:fs";

function run(d) {
  const c = d.domestic_cohort, ar = d.avex;
  const int = (a, n) => Math.floor((200 * a + n) / (2 * n));
  const pct = (a, n) => 100 * a / n;
  function dens(a,p,hi) {
    return Array.from({length:hi},(_,i)=>i+1).filter(n=>n >= a && (2*p-1)*n <= 200*a && 200*a < (2*p+1)*n);
  }
  function one(k, count, max) {
    const n = c.n, p = c.printed_integer_percent[k];
    return {count,n,printed_percent:p,exact_percent:pct(count,n),nearest_integer_percent:int(count,n),
       compatible_denominators_up_to_cohort:dens(count,p,n),compatible_denominators_up_to_200:dens(count,p,max)};
  }
  const r=c.response_counts;
  const eligible=Object.values(r).reduce((a,b)=>a+b,0);
  const response=Object.fromEntries(Object.keys(r).map(k=>[k,one(k,r[k],200)]));
  response.ORR=one("ORR",r.CR+r.PR,200);
  response.DCR=one("DCR",r.CR+r.PR+r.SD,200);
  const a=d.domestic_table2_grade_1_2.map(o=>({...o,at_full_cohort:int(o.count,c.n),exact_percent_at_full_cohort:pct(o.count,c.n),nearest_integer_denominators_max_76:dens(o.count,o.printed_integer_percent,c.n)}));
  const adjacent=d.domestic_table2_same_term_grade_3_4;
  const valid=a.slice(0,3).reduce((p,x)=>p.filter(n=>x.nearest_integer_denominators_max_76.includes(n)),a[0].nearest_integer_denominators_max_76);
  const output={
    responses_complete_total:eligible, response,
    DCR_sum_of_separately_printed_percentages:c.printed_integer_percent.CR+c.printed_integer_percent.PR+c.printed_integer_percent.SD,
    PD_complement_of_printed_DCR:100-c.printed_integer_percent.DCR,
    table2_grade_1_2:a,table2_common_denominator_of_three_controls:valid,
    table2_platelet_and_controls_common_denominator:a[3].nearest_integer_denominators_max_76.filter(n=>valid.includes(n)),
    table2_platelet_grade_3_4_at_full_cohort:int(adjacent.count,c.n),
    feliu_citation_different_slots:d.feliu.domestic_reference_slots,
    feliu_same_order_endpoint_medians:Object.keys(d.feliu.original_median_months).every(k=>d.feliu.original_median_months[k]===d.feliu.domestic_cited_median_months[k]),
    avex_arms_total:ar.arm_n[0]+ar.arm_n[1],
    avex_published_minimum_equals_inclusive_gate:ar.published_age_minimum===ar.eligibility_minimum_inclusive,
    avex_zhao_medians_match_formal_reports:ar.domestic_Zhao_pfs_months.every((v,i)=>v===ar.pfs_primary_itt.medians_months[i]) && ar.domestic_Zhao_os_months.every((v,i)=>v===ar.os_secondary_asco337.medians_months[i]),
    avex_pfs_interval_relation_to_1:ar.pfs_primary_itt.hr95ci[1]<1?"全段在1以下":"其他",
    avex_os_interval_relation_to_1:ar.os_secondary_asco337.hr95ci[0]<1&&ar.os_secondary_asco337.hr95ci[1]>1?"跨1":"其他"
  };
  if(eligible!==c.n || response.DCR.nearest_integer_percent!==72 || response.PD.nearest_integer_percent!==28 || response.ORR.nearest_integer_percent!==36 ||
      valid.join()!=="76" || a[3].nearest_integer_denominators_max_76.join()!=="53,54,55,56,57,58" ||
      output.table2_platelet_and_controls_common_denominator.length!==0 || output.avex_arms_total!==ar.n || !output.feliu_same_order_endpoint_medians) {
    throw new Error("Published aggregate check failed");
  }
  return output;
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v), null, 2) + "\n");
