import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const sum=a=>a.reduce((x,y)=>x+y,0);
const rnd=(x,d=1)=>Number(x.toFixed(d));
const contains=(p,ci)=>ci[0]<=p&&p<=ci[1];
export function compute(v) {
  const I=v.interim,J=v.jco_protocol_final,Z=v.zheng2022,L=v.five_year,H=v.hospital_five_year;
  const checks=L.rows.map((r,i)=>{
    const h=H.rows[i];
    assert.equal(h.key,r.key);
    assert.equal(h.p,r.p);
    return {key:r.key,point:r.p,hospital_ci:h.ci,formal_ci:r.ci,hospital_upper_ordered:h.ci[0]<=h.ci[1],hospital_contains_point:contains(h.p,h.ci),formal_contains_point:contains(r.p,r.ci),lower_endpoint_matches:h.ci[0]===r.ci[0],upper_endpoint_matches:h.ci[1]===r.ci[1],formal_upper_minus_printed_upper:rnd(r.ci[1]-h.ci[1])};
  });
  assert.deepEqual(checks.filter(x=>!x.hospital_upper_ordered).map(x=>x.key),["idfs_et","os_combo"]);
  assert(checks.every(x=>x.formal_contains_point&&x.lower_endpoint_matches));
  const jco_event_pct=J.analysis_n.map((n,i)=>rnd(100*J.events[i]/n));
  assert.deepEqual(jco_event_pct,J.published_event_pct);
  return {
    nct:v.nct,adult_min_age:v.adult_min_age,
    her2_from_chinese_hypothesis_specific_trial_and_mayer:[Z.hypothesis_her2,Z.stated_pallas_interim_her2,I.her2],
    version_group_sizes:[sum(I.analysis_n),sum(J.analysis_n),sum(L.analysis_n_in_abstract)],
    interim_and_final_cn_rates_match:same(Z.interim_n,I.analysis_n)&&same(Z.interim_idfs_pct,I.idfs_pct)&&same(Z.four_year_idfs_pct,J.idfs_pct),
    other_cn_table_her2_and_interim_rate_match:v.formal_zh_journal_control.her2===I.her2&&same(v.formal_zh_journal_control.idfs_pct,I.idfs_pct),
    jco_event_n:J.events,jco_event_pct,
    raw_jco_enrollment_minus_itt:J.reported_trial_enrollment-sum(J.analysis_n),
    follow_up_counts_and_median_match:same(L.analysis_n_in_abstract,H.analysis_n)&&L.median_follow_up_months===H.median_follow_up_months,
    follow_up_hr_ci_p_all_match:["idfs_hr","idfs_hr_ci","idfs_p","os_hr","os_hr_ci","os_p"].every(k=>same(L[k],H[k])),
    interval_checks:checks
  };
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const raw=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
  const got=compute(raw);
  assert.deepEqual(got,expected);
  process.stdout.write(JSON.stringify(got,null,2)+'\n');
}
