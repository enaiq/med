"use strict";
function check(e) {
  const integer = (p) => Math.round(p * 10000);
  const result = {
    randomized_total: e.trial.randomized.reduce((a, b) => a + b, 0),
    matched_os_by_arm: e.chinese.os_medians_control_first.slice().reverse()
      .every((v, i) => v === e.interim.os_medians_trial_first[i]),
    matched_followup: e.chinese.followup_months === e.interim.median_followup_months,
    nominal_p_above_stopping_boundary: e.interim.one_sided_logrank_p > e.interim.prespecified_stop_p_max,
    nominal_p_minus_boundary: (integer(e.interim.one_sided_logrank_p) - integer(e.interim.prespecified_stop_p_max)) / 10000,
    same_doi: e.chinese.refs.doi === e.interim.doi,
    matched_page_span: e.chinese.refs.printed_pages.every((v, i) => v === e.interim.pages[i]),
    printed_and_official_volume: [e.chinese.refs.printed_volume, e.interim.volume]
  };
  if (result.randomized_total !== 307 || !result.matched_os_by_arm || !result.matched_followup ||
      !result.nominal_p_above_stopping_boundary || result.nominal_p_minus_boundary !== 0.0099 ||
      !result.same_doi || !result.matched_page_span || result.printed_and_official_volume.join("/") !== "21/23")
    throw new Error("ICARIA-MM publication fields failed the cross-check");
  return result;
}
if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs = require("node:fs");
  const path = require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname, "evidence.json"), "utf8"))), null, 2));
}
