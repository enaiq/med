"use strict";
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const { works } = JSON.parse(readFileSync(join(__dirname, "sources.json"), "utf8"));
const h = works.find(w => w.id === "chen-2018").aggregate;
const l = works.find(w => w.id === "lei-2016").aggregate;
const sum = arr => arr.reduce((a,b) => a+b,0);
const round1 = p => Math.round(p*10)/10;
const group= language => {
  const counts = h.group_counts_ordered[language];
  return { n_in_printed_order: counts, total: sum(counts), location_label_slot_count: counts[2], location_label:h.label_for_four[language] };
};
const proportions=l.printed_bilingual_os_cells.map(v => {
  const percent=100*v.numerator/v.denominator;
  // For a displayed one-decimal percentage p with integer p10=10*p:
  // p-0.05 <= 100*x/d < p+0.05, evaluated with integers.
  const p10=Math.round(v.printed_percent*10),d=v.denominator;
  const nums=[];
  for(let x=0;x<=d;x++){
    if(2000*x>=(2*p10-1)*d&&2000*x<(2*p10+1)*d)nums.push(x);
  }
  return {...v, ordinary_percent:Number(percent.toFixed(8)),ordinary_percent_1dp:round1(percent), compatible_integer_numerators:nums};
});
console.log(JSON.stringify({
  primary_18: { published_n:h.all_verrucous_n,published_age_range_years:h.age_years,zh:group("zh"),en:group("en") },
  mixed_149: { published_n:l.all_histologies_n,histology_sum:sum(l.histology_counts_ordered),verrucous_label_n:l.verrucous_n,followup_group_n:l.followed_n,followup_ranges_years:l.followup_range_years,upper_bound_difference_years:l.followup_range_years.en[1]-l.followup_range_years.zh[1],proportions }
},null,2));
