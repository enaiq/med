import {readFileSync} from 'node:fs';

function verify(e) {
  const total=a=>a.reduce((x,y)=>x+y,0);
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  return {
    random_total:total(e.final.randomized),
    safety_total_from_printed_denominators:total(e.final.printed_safety_denominator),
    random_minus_safety_by_group:e.final.randomized.map((n,i)=>n-e.final.printed_safety_denominator[i]),
    early_cn_matches_author_safety_label:e.cn.safety_summary_population===e.first.safety_summary_population,
    random_counts_match_three_publications:same(e.cn.randomized_reported,e.first.randomized)&&same(e.first.randomized,e.final.randomized),
    os_pair_matches_three_publications:same(e.cn.median_os_months,e.first.median_os_months)&&same(e.first.median_os_months,e.final.median_os_months)
  };
}

const e=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(e),null,2)+'\n');
