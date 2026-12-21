import { readFileSync } from "node:fs";

function run(d) {
  const {wang_2014:c, kasper_2013:k, bramwell_1994:b, woll_2012:w, le_cesne_2014:l, consensus_2019:h} = d;
  const sum = xs => xs.reduce((a, b) => a+b, 0);
  const chk = (condition, label) => { if (!condition) throw new Error(label); };
  const eligible = sum(b.eligible_analysis);
  const totalRandomized = sum(w.randomized_ITT);
  chk(c.local_70_doi===k.doi && c.claiming_trial_publication_year===k.print_year, "exact citation/year");
  chk(h.woll_doi===w.doi, "exact 2019 citation");
  chk(eligible===317 && b.entered===468, "Bramwell analysis count");
  chk(totalRandomized===351 && totalRandomized-w.later_classified_ineligible_kept_in_ITT===313, "Woll randomized analysis count");
  chk(l.pooled_table1[0]===b.entered && l.pooled_table1[1]===totalRandomized && sum(l.pooled_table1)===l.pooled_table1_n, "pooled header");
  chk(k.total!==l.pooled_table1_n, "two different pooled analyses");
  chk(Number(w.overall_survival_p)>0.05 && Number(w.relapse_free_survival_p)>0.05, "aggregate endpoints at nominal threshold");
  return {
    local_reference_70_design:k.study_design,
    local_reference_70_years:[k.online_year,k.print_year],
    Kasper_in_total:k.total,
    Le_Cesne_table1_in_total:l.pooled_table1_n,
    pooled_total_difference:l.pooled_table1_n-k.total,
    Bramwell_eligible:eligible,
    Bramwell_entered_minus_eligible:b.entered-eligible,
    Woll_ITT:totalRandomized,
    Woll_postrandomization_ineligible_retained:w.later_classified_ineligible_kept_in_ITT,
    Woll_OS_hazard_ratio_and_p:[w.overall_survival_hr,w.overall_survival_p],
    Woll_RFS_hazard_ratio_and_p:[w.relapse_free_survival_hr,w.relapse_free_survival_p],
    Le_Cesne_overall_adjusted_endpoint_labels:[l.overall_adjusted_RFS_favorable,l.overall_adjusted_OS_favorable]
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v), null, 2) + "\n");
