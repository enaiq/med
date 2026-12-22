"use strict";

const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { works } = JSON.parse(readFileSync(join(__dirname, "sources.json"), "utf8"));
const { aggregate: a } = works.find(w => w.key === "hu-yang-2020");
const sum = xs => xs.reduce((n, x) => n + x, 0);
const rows = a.table_1_histology;
const m = rows.find(x => x.label === "膀胱平滑肌肉瘤");
const groups = a.results_group_roles.map(x => x.n);
const result = {
  full_population_age_years: a.age_years,
  enrolment_n: a.enrolment_n,
  results_groups_and_total: { ordered_n: groups, sum_n: sum(groups) },
  table_1: {
    title_population: a.table_1_title_population_label,
    title_n: a.table_1_title_n,
    six_printed_histology_counts: rows.map(x => x.count),
    histology_sum: sum(rows.map(x => x.count)),
    lms_label: m.label,
    lms_printed_count: m.count,
    lms_printed_percent: m.printed_percent,
    lms_percent_recalculated: Number((100*m.count/a.table_1_title_n).toFixed(8)),
    lms_percent_rounded_one_decimal: Number((100*m.count/a.table_1_title_n).toFixed(1))
  },
  table_2_same_paper_count_control: {
    ordered_n: a.table_2_group_n_in_order,
    same_as_results_groups: groups.every((n,i) => n === a.table_2_group_n_in_order[i]),
    last_group_label: a.table_2_last_group_label
  }
};
console.log(JSON.stringify(result, null, 2));
