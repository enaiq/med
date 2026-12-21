import { readFileSync } from "node:fs";

function run(d) {
  const j=d.bonner_IMCL9815, R=d.rtog_0522_positive_analysis_population_control;
  const a=j.domestic_2013, u=j.first, b=j.five_year, w=j.domestic_2015;
  const n = x => x.reduce((a,b)=>a+b,0);
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const digits=x=>String(x).split("").sort().join("");
  const e=a.printed_percent_tenths[0],o=b.OS.percent_tenths_at_five_years[0];
  const x=a.printed_PFS_label;
  const out={
    bonner_randomization_total:n(j.random),
    xu_2013_printed_pfs_matches_formal_2006_OS:{months:eq(x.months,u.OS.median_months),hr:x.hr===u.OS.hr,p:x.p===u.OS.p},
    xu_2013_printed_pfs_matches_formal_2006_PFS:{months:eq(x.months,u.PFS.median_months),hr:x.hr===u.PFS.hr,p:x.p===u.PFS.p},
    xu_2013_local_control:{medians_match:eq(a.LRC.median_months,u.LRC.median_months),p_matches:a.LRC.p===u.LRC.p,printed_hr:a.LRC.stated_hr,formal_hr:u.LRC.hr,printed_equals_CI_upper:a.LRC.stated_hr===u.LRC.hr95ci[1]},
    xu_2013_five_year:{domestic_rate:e/10,formal_rate:o/10,difference_percentage_points:(e-o)/10,control_matches:a.printed_percent_tenths[1]===b.OS.percent_tenths_at_five_years[1],same_digits_in_different_order:e!==o&&digits(e)===digits(o)},
    wh_2015_months_match_formal_medians:eq(w.printed_months,b.OS.median_months),
    wh_2015_landmark_rates_match:eq(w.printed_percent_tenths,b.OS.percent_tenths_at_five_years),
    bonner_same_OS_medians_at_two_analyses:eq(u.OS.median_months,b.OS.median_months),
    bonner_OS_p_by_publication:[u.OS.p,b.OS.p],
    rtog_0522:{enrolled:R.reported_enrolled,conference_evaluable:n(R.conference_evaluable),formal_article_analyzed:R.reported_enrolled-R.article_excluded_ineligible-R.article_excluded_followup_unavailable}
  };
  if(out.bonner_randomization_total!==j.n_random || !Object.values(out.xu_2013_printed_pfs_matches_formal_2006_OS).every(Boolean) ||
    Object.values(out.xu_2013_printed_pfs_matches_formal_2006_PFS).some(Boolean) || out.xu_2013_five_year.difference_percentage_points!==0.9 ||
    !out.xu_2013_local_control.printed_equals_CI_upper || !out.wh_2015_months_match_formal_medians ||
    out.rtog_0522.formal_article_analyzed!==R.article_analyzed || out.rtog_0522.conference_evaluable!==895)throw Error("Aggregate controls differ");
  return out;
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v), null, 2) + "\n");
