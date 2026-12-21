import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const diff=(a,b)=>a.map((x,i)=>x-b[i]);
export function compute(v) {
  const C=v.caca,A=v.asco,N=v.nejm2024;
  assert.deepEqual(A.randomized_n,v.fda.randomized_n);
  assert.equal(A.randomized_n.reduce((s,x)=>s+x,0),N.overall_n);
  assert.equal(C.referenced_doi,N.doi);
  assert.equal(C.reference_mark,C.separate_citing_sentence_reference);
  assert.equal(C.total_os_year,7);
  const y7=diff(C.total_os_pct,A.year7.os_pct),y8=diff(C.total_os_pct,A.year8.os_pct);
  const gap=a=>a[0]-a[1];
  const maxClaim7Placebo=C.total_os_pct[1]+.5,minAuthor8Placebo=A.year8.os_pct[1]-.5;
  const out={
    original_randomized_total:N.overall_n,
    age_range:v.fda.actual_age_range,
    caca_year7_printed_os_pct:C.total_os_pct,
    official_author_year7_os_pct:A.year7.os_pct,
    official_author_year8_os_pct:A.year8.os_pct,
    caca_minus_official_year7_pp:y7,
    caca_combination_matches_different_year8:A.year8.os_pct[0]===C.total_os_pct[0],
    placebo_caca_does_not_match_either_published_time:y7[1]!==0&&y8[1]!==0,
    printed_caca_and_author_year7_between_arm_gap_pp:[gap(C.total_os_pct),gap(A.year7.os_pct)],
    placebo_rounded_consistency_check_same_os_curve:{earlier_claim_rounding_upper:maxClaim7Placebo,later_author_rounding_lower:minAuthor8Placebo,minimum_order_violation_pp:minAuthor8Placebo-maxClaim7Placebo,new_km_estimate_inferred:false},
    whole_trial_final_os:N.os,
    same_reference_identity_for_two_citing_roles:{reference:C.reference_mark,therapy_setting_in_other_cn_sentence:C.separate_citing_sentence_role,trial_name_in_other_cn_sentence:C.separate_citing_sentence_trial,referenced_article_trial:N.trial,referenced_article_setting:N.setting},
    controls:{same_adult_randomization:same(A.randomized_n,v.fda.randomized_n),year7_at_risk:A.year7.at_risk,year8_at_risk:A.year8.at_risk,at_risk_count_is_not_rate_denominator:true}
  };
  assert.deepEqual(y7,[-2,-21]);
  assert.equal(out.placebo_rounded_consistency_check_same_os_curve.minimum_order_violation_pp,19);
  return out;
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const v=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
  const got=compute(v);
  assert.deepEqual(got,expected);
  process.stdout.write(JSON.stringify(got,null,2)+'\n');
}
