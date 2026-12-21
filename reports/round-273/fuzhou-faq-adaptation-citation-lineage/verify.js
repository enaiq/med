"use strict";
const fs = require("node:fs");
const path = require("node:path");
const input = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf-8"));
const f = input.fuzhou;
const eligibleAfterExclusions = f.completed - f.excluded;
const percentage = (100 * f.analyzed) / f.completed;
const pctOneDigit = Math.round(10 * percentage) / 10;
const r44 = input.references.find(row => row.number === 44);
const r45 = input.references.find(row => row.number === 45);
const checks = {
  cohortFlowMatches: eligibleAfterExclusions === f.analyzed,
  responseDisplayMatches: pctOneDigit === f.printed_response_percent,
  englishOriginCitationMatchesIdentity: r44.first_author === "Pfeffer" && r44.year === 1982,
  laterCitationHasWuArticleIdentity: r45.first_author === "Wu" && r45.year === 2023
};
if (!Object.values(checks).every(Boolean)) throw new Error(JSON.stringify(checks));
console.log(JSON.stringify({
  quotedAdaptationAttribution: f.faq_community_adaptation_person_in_methods,
  printedCitation44: r44, printedCitation45: r45,
  actualFuzhouAgeRangeYears: f.age_range_years, observedFaqAlpha: f.faq_alpha,
  completed: f.completed, cohortAfterExclusions: eligibleAfterExclusions,
  computedResponsePercent: percentage, computedOneDigitResponsePercent: pctOneDigit, checks
}, null, 2));
