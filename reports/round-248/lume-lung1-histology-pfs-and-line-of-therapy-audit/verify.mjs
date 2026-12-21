import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

function randSum(a) { return a.reduce((s,t)=>s+t,0); }
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const rd=(x,d=1)=>Number(x.toFixed(d));
const pack=(r)=>[...r.pfs_medians,r.hr,r.p];
function ordinary1Decimal(n,k) {return Math.floor((1000*k+0.5*n)/n)/10;}
export function compute(v) {
  const a=v.ema.primary_overall,b=v.ema.primary_adenocarcinoma,c=v.ema.followup_squamous,d=v.ema.followup_overall,cn=v.china_journal,o=v.original,h=v.hospital_news_789;
  const row_checks=Object.entries(v.ema).map(([key,r])=>{
    const rates=r.n.map((n,i)=>ordinary1Decimal(n,r.pfs_events[i]));
    assert.deepEqual(rates,r.event_pct);
    assert(r.n.every((n,i)=>n<=v.randomized_n[i]&&r.pfs_events[i]<=n));
    return {key,table:r.table,events:r.pfs_events,denominators:r.n,rounded_event_pct:rates,printed_rates_match:true};
  });
  assert.deepEqual(v.randomized_n,d.n);
  assert.equal(randSum(v.randomized_n),1314);
  const vector=pack({pfs_medians:cn.pfs_medians,hr:cn.pfs_hr,p:cn.pfs_p});
  const position=Object.entries(v.ema).filter(([,r])=>same(pack(r),vector)).map(([k])=>k);
  assert.deepEqual(position,["primary_overall"]);
  return {
    randomized_total:randSum(v.randomized_n),
    pfs_primary_regulatory_tabulated_total:randSum(a.n),
    randomized_minus_primary_regulatory_tabulated_by_arm:v.randomized_n.map((n,i)=>n-a.n[i]),
    china_printed_statement_vector:vector,
    exact_vector_matches_among_listed_ema_rows:position,
    primary_adenocarcinoma_vector:pack(b),
    followup_squamous_vector:pack(c),
    same_pfs_vector_in_hospital_news:same([h.pfs_medians[0],h.pfs_medians[1],h.pfs_hr,h.pfs_p],vector),
    same_adenocarcinoma_os_vector_cn_and_original:same(cn.adenocarcinoma_os_medians,o.adenocarcinoma_os_medians)&&cn.adenocarcinoma_os_hr===o.adenocarcinoma_os_hr&&cn.adenocarcinoma_os_p===o.adenocarcinoma_os_p,
    same_overall_os_hospital_medians_and_rounded_p:same(h.os_medians,o.whole_os_medians)&&h.os_p_rounded===rd(o.whole_os_p,2),
    published_treatment_timing:{institution_news:v.hospital_news_789.reported_previous_docetaxel_line,study_assignment:v.registry.common_randomized_second_line_drug,previous_docetaxel_to_treat_nsclc:v.registry.prior_docetaxel_to_treat_nsclc},
    row_checks
  };
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const values=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
  const got=compute(values);
  assert.deepEqual(got,expected);
  process.stdout.write(JSON.stringify(got,null,2)+'\n');
}
