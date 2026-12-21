import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

function check(condition, label) {
  if (!condition) throw new Error(label);
}
const plus=(a,b)=>a+b;
const sum=a=>a.reduce(plus,0);
const pct=(n,d)=>Number((100*n/d).toFixed(4));
const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const between=(a,b)=>Math.round((Date.parse(b+'T00:00:00Z')-Date.parse(a+'T00:00:00Z'))/86400000);

export function verify(v) {
  const {trial:t,finding_1:a,finding_2:b,finding_3:c}=v;
  const n=sum(t.randomized);
  check(n===a.author_enrolled&&n-a.domestic_enrolled===7,'enrollment');
  check(t.age_range_years.every(x=>x[0]>=18),'adult ranges');
  const fields=[...a.domestic_pfs_months,...a.domestic_response_pct,...a.domestic_report_p];
  const early=[...a.author_pfs_months,...a.author_all_patient_response_pct,...a.author_report_p];
  const matched=fields.map((x,i)=>x===early[i]);
  check(matched.every(Boolean)&&a.p_comparator==='<','early edition pairs and P limits');
  check(!equal(a.domestic_response_pct,a.author_measurable_disease_response_pct),'response sets');
  const her=[0,1,2].map(i=>b.her2_counts_by_arm.reduce((p,arm)=>p+arm[i],0));
  check(equal(b.her2_counts_by_arm.map(sum),t.randomized),'HER2 row sums');
  check(equal(her.map(k=>Math.round(100*k/n)),b.ema_rounded_her2_status_pct),'EMA rounded HER2');
  const adjuv=b.prior_adjuvant_nonzero_categories_by_arm.map(sum);
  check(equal(adjuv,b.prior_adjuvant_counts_by_arm),'printed adjuvant categories');
  check(equal(adjuv.map((k,i)=>k+b.no_prior_adjuvant_counts_by_arm[i]),t.randomized),'previous adjuvant row sums');
  const independent=Math.round(10*(b.independent_review_pfs_months[0]-b.independent_review_pfs_months[1]))/10;
  const ecog=Math.round(10*(b.same_review_ecog_reanalysis_pfs_months[0]-b.same_review_ecog_reanalysis_pfs_months[1]))/10;
  check(independent===b.domestic_pfs_gain_months&&ecog===5.6,'two review contrasts');
  check(Number(c.proposed_withdrawal.slice(0,4))===c.domestic_withdrawal_year,'year pairing');
  check(Number(c.effective_final_withdrawal.slice(0,4))===c.domestic_withdrawal_year+1,'final year');
  return {
    trial:t.id,
    age_range_years:t.age_range_years,
    enrollment:{domestic:a.domestic_enrolled,author:a.author_enrolled,randomized:n,difference:n-a.domestic_enrolled,matching_result_fields:matched.filter(Boolean).length,result_fields_checked:matched.length,author_pfs_events:a.analysis_pfs_events},
    baseline:{her2_status_order:b.her2_status_order,her2_counts:her,her2_percentages:her.map(k=>pct(k,n)),her2_not_listed_as_negative_count:sum(her.slice(1)),prior_adjuvant_count:sum(adjuv),prior_adjuvant_percent:pct(sum(adjuv),n),irf_pfs_absolute_gain_months:independent,ecog_reanalysis_pfs_absolute_gain_months:ecog},
    dates:{domestic_year:c.domestic_withdrawal_year,proposed:c.proposed_withdrawal,effective:c.effective_final_withdrawal,notice_publication:c.federal_register_notice,proposal_to_effective_days:between(c.proposed_withdrawal,c.effective_final_withdrawal)}
  }
}
if (typeof process !== 'undefined' && process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const source=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  console.log(JSON.stringify(verify(source),null,2));
}
