"use strict";
// Only compare the publication fields in their stated roles; no trial inference.
function check(x) {
  const a=x.data.author2017, h=x.data.hospital2017;
  const same=(u,v)=>JSON.stringify(u)===JSON.stringify(v);
  const flags={
    guide_same_phrase_in_2019_and_2021:x.sources.guide2019.phrase===x.sources.guide2021.phrase,
    same_arm_order_and_counts:same(a.groups,h.groups)&&same(a.randomized,h.randomized),
    hospital_pfs_pair_matches_author_followup:same(h.printedIrfPfsMonths,a.medianFollowupMonthsAtIrfPfsReporting),
    hospital_followup_pair_matches_author_pfs:same(h.printedMedianFollowupMonths,a.irfPfsMonths),
    both_pairs_differ_in_the_same_roles:!same(h.printedIrfPfsMonths,a.irfPfsMonths)&&!same(h.printedMedianFollowupMonths,a.medianFollowupMonthsAtIrfPfsReporting),
    hospital_pfs_and_os_print_same_p:h.printedIrfPfsP===h.printedInterimOsP&&h.printedIrfPfsP===a.irfPfsP,
    author_abstract_os_p_is_blank:a.interimOsPprintedInAbstract===null,
    interim_os_medians_and_hr_match:same(h.printedInterimOsMonths,a.interimOsMonths)&&h.printedInterimOsHr===a.interimOsHr
  };
  if(!Object.values(flags).every(Boolean)) throw Error("Publication-field check failed");
  return {
    flags,
    randomized_total:a.randomized.reduce((sum,v)=>sum+v,0),
    author_median_followup_minus_pfs_by_arm_months:a.medianFollowupMonthsAtIrfPfsReporting.map((v,i)=>Number((v-a.irfPfsMonths[i]).toFixed(1))),
    author_interim_os_median_difference_months:Number((a.interimOsMonths[1]-a.interimOsMonths[0]).toFixed(1))
  };
}
if(typeof module!=="undefined"&&require.main===module){
  const fs=require("node:fs"), path=require("node:path");
  const input=JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"));
  process.stdout.write(JSON.stringify(check(input),null,2)+"\n");
}
