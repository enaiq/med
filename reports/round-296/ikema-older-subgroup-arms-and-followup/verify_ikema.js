"use strict";
function check(e) {
  const count = e.trial.group_n.reduce((a, b) => a + b, 0);
  const older = e.older_primary;
  const pct = 100 * older.older_n / count;
  const key = (a) => a.join("|");
  const o = {
    randomized_total: count,
    age_layers_total: older.older_n + older.younger_n,
    age_percent: Number(pct.toFixed(4)),
    age_percent_at_print_precision: Number(pct.toFixed(1)),
    bibliography_matches_subgroup_arms: key(e.domestic.older_bibliography.reference_names) === key(older.groups),
    same_domestic_overall_arms: key(e.domestic.overall.labels) === key(older.groups),
    subgroup_text_in_domestic_publication: e.domestic.older_sentence.stated_group_labels,
    trial_subgroup_publication_arms: older.groups,
    identical_interim_followup_months: e.domestic.overall.followup_value_months === e.followup_interim.months,
    statistical_roles: [e.domestic.overall.followup_label, e.followup_interim.statistic_display]
  };
  if (count !== e.trial.randomized || o.age_layers_total !== count ||
      o.age_percent_at_print_precision !== e.domestic.older_sentence.percent ||
      !o.bibliography_matches_subgroup_arms || !o.same_domestic_overall_arms ||
      key(o.subgroup_text_in_domestic_publication) === key(o.trial_subgroup_publication_arms) ||
      !o.identical_interim_followup_months || o.statistical_roles[0] === o.statistical_roles[1])
    throw new Error("IKEMA publication fields failed the cross-check");
  return o;
}
if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"))), null, 2));
}
