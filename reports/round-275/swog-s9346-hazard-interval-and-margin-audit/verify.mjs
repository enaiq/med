import { readFileSync } from 'node:fs';
function audit(x) {
  const a=x.published.cua,b=x.published.nejm;
  const r=(z)=>Math.round(z*100)/100;
  const eq=(v,w)=>v.length===w.length&&v.every((t,i)=>t===w[i]);
  return {traced_reference:a.reference_of_record??a.reference,
    printed_lower_limit_delta:r(b.ci[0]-a.ci[0]),same_upper_limit:b.ci[1]===a.ci[1],
    hazard_ratio_point_relative_excess_pct:r((b.hr_intermit_over_continuous-1)*100),
    prespecified_margin_relative_excess_pct:r((b.prespecified_noninferiority_hr_margin-1)*100),
    published_cua_relative_excess_pct:a.reported_excess_pct,
    observed_ci_straddles_no_difference:b.ci[0]<1 && b.ci[1]>1,
    observed_ci_straddles_margin:b.ci[0]<b.prespecified_noninferiority_hr_margin && b.ci[1]>b.prespecified_noninferiority_hr_margin,
    exact_analysis_counts_match:eq(a.analysis_n_continuous_intermit,b.analysis_n_continuous_intermit),
    analysis_n_total:b.analysis_n_continuous_intermit.reduce((h,i)=>h+i,0),
    followup_and_medians_agree:a.median_followup_years===b.median_followup_years && eq(a.median_os_years_continuous_intermit,b.median_os_years_continuous_intermit) };
}
const e = JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(audit(e),null,2)+'\n');
