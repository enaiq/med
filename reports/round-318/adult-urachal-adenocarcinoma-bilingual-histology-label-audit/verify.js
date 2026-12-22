"use strict";

const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { works } = JSON.parse(readFileSync(join(__dirname, "sources.json"), "utf8"));
const { confirmed_aggregate: a } = works.find(x => x.key === "ke-2020");
const sum = xs => xs.reduce((n, x) => n + x, 0);
const zh = a.zh_ordered_category_counts;
const en = a.en_ordered_category_counts;
const z = zh.at(-1);
const e = en.at(-1);
const main = {
  published_people: a.total_people,
  published_adenocarcinoma_people: a.adenocarcinoma_people,
  published_age_range_years: a.adult_age_years,
  other_five_sum: { zh: sum(zh.slice(0,-1)), en: sum(en.slice(0,-1)) },
  six_category_sum: { zh: sum(zh), en: sum(en) },
  all_six_counts_align_in_printed_order: zh.length === en.length && zh.every((n,i) => n === en[i]),
  last_slot: {
    zh: { label: a.zh_last_category, n: z },
    en: { label: a.en_last_category, n: e },
    published_total_less_other_five: a.adenocarcinoma_people - sum(zh.slice(0,-1))
  }
};
console.log(JSON.stringify(main, null, 2));
