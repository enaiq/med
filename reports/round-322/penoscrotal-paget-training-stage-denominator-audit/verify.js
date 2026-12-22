"use strict";
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { works } = JSON.parse(readFileSync(join(__dirname, "sources.json"), "utf8"));
const { aggregate: a } = works.find(w => w.key === "frontiers-2022");
const sum = xs => xs.reduce((n,x)=>n+x,0);
const row = (stage,site) => ({ stage, stage_sum:sum(stage), primary_site:site, primary_site_sum:sum(site) });
const diff=(x,y)=>x.map((n,i)=>n-y[i]);
const train=[
  row(a.table_1_training_stage_n,a.table_1_training_site_n),
  row(a.table_2_css_training_stage_n,a.table_2_css_training_site_n),
  row(a.table_3_os_training_stage_n,a.table_3_os_training_site_n)
];
console.log(JSON.stringify({
  stage_label:a.stage_label,
  stage_order:a.stages_in_order,
  primary_site_order:a.primary_sites_in_order,
  training:{
    published_n:a.training_n,
    results_text_stage:a.results_training_stage_n,
    table_1:train[0],
    table_2_css:train[1],
    table_3_os:train[2],
    table_2_minus_table_1:diff(train[1].stage,train[0].stage),
    table_3_minus_table_1:diff(train[2].stage,train[0].stage)
  },
  external:{screened_n:a.external_screened_n,included_n:a.external_included_n,table_1:row(a.table_1_external_stage_n,a.table_1_external_site_n)}
},null,2));
