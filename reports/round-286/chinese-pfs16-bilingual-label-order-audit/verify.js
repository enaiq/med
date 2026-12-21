'use strict';
const fs=require('node:fs');
const path=require('node:path');
const a=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const {zh,en}=a.abstracts;
const positions=zh.ordered_labels.map((id,i)=>({
  place:i+1,
  zh_label:a.label_ids[id],
  en_label:a.label_ids[en.ordered_labels[i]],
  identical_statistic_at_place:JSON.stringify(zh.ordered_statistics[i])===JSON.stringify(en.ordered_statistics[i]),
  OR:zh.ordered_statistics[i].or,P:zh.ordered_statistics[i].p,
  main_text_named_OR_for_chinese_label:a.main_text_2_5[id],
  main_text_named_OR_for_english_label:a.main_text_2_5[en.ordered_labels[i]]
}));
console.log(JSON.stringify({n:a.n,groups_sum:a.group_sizes.fatigue+a.group_sizes.other,source_age_interval:a.inclusion_age_years,positions,english_explicit_respectively:en.explicit_respectively,names:a.tool_labels},null,2));
