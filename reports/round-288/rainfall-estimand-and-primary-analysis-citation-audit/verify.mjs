import { readFileSync } from "node:fs";

function verify(e) {
  const cn=e.public_sources[0], eu=e.public_sources[3], as=e.public_sources[2], paper=e.public_sources[1];
  const [pfs,os]=eu.analyses;
  const sum=arr=>arr.reduce((acc,x)=>acc+x,0);
  const eq=(a,b)=>a.length===b.length && a.every((v,i)=>v===b[i]);
  const monthDiff=arr=>{
    const hundredths=s=>{if(!/^\d+\.\d{2}$/.test(s)) throw Error('two decimals expected');return Number(s.replace('.',''));};
    return ((hundredths(arr[0])-hundredths(arr[1]))/100).toFixed(2);
  };
  const result = {
    exact_match_to_EU: {investigator_PFS: eq(cn.investigator_pfs_med,pfs.medians), OS:eq(cn.os_med,os.medians)},
    in_months: {PFS_two_printed_medians_delta:monthDiff(pfs.medians),OS_two_printed_medians_delta:monthDiff(os.medians)},
    populations: {primary_sum:sum(pfs.denominators),all_randomized_sum:sum(os.denominators),difference:sum(os.denominators)-sum(pfs.denominators)},
    identical_trial_and_independent_count_checks: cn.citation_to_trial_doi===e.trial.doi && as.first_randomized_n===sum(pfs.denominators) && eq(paper.all_randomized,os.denominators),
    reported_estimates:e.reported_effects.map(v=>({analysis:v.name,hr:v.hr,ci95:v.ci95,reported_p:v.p,interval_entirely_below_1:v.ci95[1]<1,p_below_0_05:v.p<0.05})),
  };
  if (!Object.values(result.exact_match_to_EU).every(Boolean) || !result.identical_trial_and_independent_count_checks || result.populations.primary_sum!==508 || result.populations.all_randomized_sum!==645 || result.in_months.PFS_two_printed_medians_delta!=="0.33") throw Error('evidence transcription / reconciliation check');
  return result;
}

const evidence=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(verify(evidence),null,2)+"\n");
