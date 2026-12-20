'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const rnd=(x)=>Number(x.toFixed(9));
function edges(p){
  const decimals=p.split('.')[1].length, v=Number(p), h=0.5*10**(-decimals);
  return [rnd(v-h),rnd(v+h)];
}
function bound(k,a,r){
  const s=1-a*(k-1)/k, required=(1-s)/Math.sqrt(s*(k-2+s));
  const b=2+(k-2)*r*r, alphaUpper=k/(k-1)*(1-2/(b+Math.sqrt(b*b-4*(1-r*r))));
  return {required,alphaUpper};
}
const domains=d.domains.map(([en,zh,k,alpha,rlo,rhi,icc1,icc2])=>{
  const au=edges(alpha), im=edges(rlo), ax=edges(rhi), {required,alphaUpper}=bound(k,au[0],ax[1]);
  return {
    en,zh,k,alpha_printed:alpha,alpha_nearest_3d_wide:au,printed_corrected_range:[rlo,rhi],
    r_max_required_min:rnd(required),printed_r_max_allowed:ax[1],
    r_gap_lower:rnd(required-ax[1]),
    alpha_upper_if_r_max_as_printed:rnd(alphaUpper),
    separation_in_this_necessary_condition:required>ax[1],
    two_item_symmetry_separation:k===2 ? im[1]<ax[0] : null,
    two_item_nearest_r_endpoints_gap:k===2 ? rnd(ax[0]-im[1]) : null,
    icc_interrater:Number(icc1),icc_retest:Number(icc2)
  };
});
const span=(k)=>[Math.min(...domains.map(r=>r[k])).toFixed(3),Math.max(...domains.map(r=>r[k])).toFixed(3)];
const residence={text:edges(d.residence.sd_text),table:edges(d.residence.sd_table)};
const output={
  assumptions:["common sample and observation weights","identical domain scoring vector", "ordinary Cronbach alpha and corrected within-domain Pearson item-rest correlations computed at same score scaling", "single closed rounding interval at printed precision"],
  domains,
  scored_items_across_domains:domains.reduce((s,r)=>s+r.k,0),
  domains_separated:domains.filter(r=>r.separation_in_this_necessary_condition).length,
  two_item_domain:domains.find(r=>r.k===2),
  reported_residence_sd:{...residence,minimum_separation:rnd(Math.max(residence.text[0],residence.table[0])-Math.min(residence.text[1],residence.table[1])),center_difference:rnd(Number(d.residence.sd_text)-Number(d.residence.sd_table))},
  positive_controls:{
    two_icc_spans:{interrater:span("icc_interrater"),retest:span("icc_retest")},
    icc_summary_totals_equal:JSON.stringify(d.icc_controls.totals.table)===JSON.stringify(d.icc_controls.totals.abstract),
    age_exact_table_prose_match:JSON.stringify(d.age_positive_control.prose)===JSON.stringify(d.age_positive_control.table)
  }
};
assert.strictEqual(output.scored_items_across_domains,37);
assert.strictEqual(output.domains_separated,5);
assert(output.two_item_domain.two_item_symmetry_separation);
assert.deepStrictEqual(output.positive_controls.two_icc_spans.interrater,d.icc_controls.interrater_span_prose);
assert.deepStrictEqual(output.positive_controls.two_icc_spans.retest,d.icc_controls.retest_span_prose);
assert(output.positive_controls.icc_summary_totals_equal && output.positive_controls.age_exact_table_prose_match);
process.stdout.write(JSON.stringify(output,null,2)+'\n');
