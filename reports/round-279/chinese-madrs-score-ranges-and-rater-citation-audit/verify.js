"use strict";
const {readFileSync}=require("node:fs");
const {join}=require("node:path");
const o=JSON.parse(readFileSync(join(__dirname,"inputs.json"),"utf8"));
const a=o.traditional_chinese_2023,b=o.mainland_reference_labels,c=o.paired_positive_control;
const sum=v=>v.reduce((x,y)=>x+y,0);
const round=x=>Number(x.toFixed(12));
const d0=Math.abs(c.t)/Math.sqrt(c.n);
const half=.5*10**(-c.t_precision);
const dr=[(Math.abs(c.t)-half)/Math.sqrt(c.n),(Math.abs(c.t)+half)/Math.sqrt(c.n)];
console.log(JSON.stringify({
  table_rows:sum(a.range_counts_table),
  prose_rows:sum(a.range_counts_results_paragraph),
  counts_table_minus_results:a.range_counts_table.map((v,i)=>v-a.range_counts_results_paragraph[i]),
  discussion_two_counts_match_table:a.range_counts_discussion_explicit.upper4===a.range_counts_table[0]&&a.range_counts_discussion_explicit.upper5===a.range_counts_table[1],
  agreement_in_published_numbers:b.source_madrs.map((v,i)=>v===b.citing_madrs[i]),
  paired_d_z_magnitude:round(d0),
  paired_d_z_from_t_rounding_interval:dr.map(round),
  every_allowed_d_rounds_to_printed:dr.every(v=>v.toFixed(2)===c.printed_cohen_d_absmagnitude.toFixed(2))
},null,2));
