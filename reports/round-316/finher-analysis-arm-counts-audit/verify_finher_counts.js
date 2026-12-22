// Node compatibility: node verify_finher_counts.js [evidence.json]
function check(x) {
  const c = x.primary_finding;
  const sum = a => a.reduce((v, n) => v + n, 0);
  const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
  const result = {
    order: c.comparison_order,
    china_table4: c.china_table4_analysis_n,
    author_2005: c.author_2005_analysis_n,
    author_2006: c.author_2006_efficacy_n,
    china_minus_authors: c.china_table4_analysis_n.map((n, i) => n - c.author_2006_efficacy_n[i]),
    is_reversed_in_table4: same(c.china_table4_analysis_n, [...c.author_2006_efficacy_n].reverse()),
    author_reports_agree_on_analysis_n: same(c.author_2005_analysis_n, c.author_2006_efficacy_n),
    china_table4_total: sum(c.china_table4_analysis_n),
    author_efficacy_total: sum(c.author_2006_efficacy_n),
    comparison_randomized_total: sum(c.author_2006_second_randomization_n),
    full_trial_randomized: c.author_2006_trial_randomization_n,
    china_table2_matches_second_randomized_total: Object.values(c.china_table2_label_each_n).every(n => n === sum(c.author_2006_second_randomization_n)),
    four_stats_identify_conference_presentation: same([...c.table4_printed_stats.dfs, ...c.table4_printed_stats.os], [...c.conference_label_stats.rfs, ...c.conference_label_stats.os]),
    formal_paper_different_rfs_pair: !same(c.full_paper_rfs_stats, c.conference_label_stats.rfs)
  };
  if (!result.is_reversed_in_table4 || !result.author_reports_agree_on_analysis_n || !result.china_table2_matches_second_randomized_total ||
      !result.four_stats_identify_conference_presentation || !result.formal_paper_different_rfs_pair ||
      result.china_table4_total !== 231 || result.author_efficacy_total !== 231 || result.comparison_randomized_total !== 232)
    throw Error("Published role/count comparison failed");
  return result;
}
if (typeof process !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs"), path = require("node:path");
  const x = JSON.parse(fs.readFileSync(process.argv[2] || path.join(__dirname, "evidence.json"), "utf8"));
  process.stdout.write(JSON.stringify(check(x), null, 2) + "\n");
}
