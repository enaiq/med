import { readFileSync } from "node:fs";

function run(d) {
  const j=d.us_oncology_9735, pc=d.pacs_01, src=pc.original, cn=pc.domestic;
  const last = a => a[a.length-1];
  const sum = a => a.reduce((a,b)=>a+b,0);
  const eq = (a,b) => JSON.stringify(a)===JSON.stringify(b);
  // Percent entries stored in tenths of a percentage point; half-width in hundredths.
  const interval = x => [10*x-5,10*x+5];
  const pcp=last(src.DFS.percent_in_tenths_of_pp), cncp=last(cn.DFS.percent_in_tenths_of_pp);
  const gap = interval(cncp)[0] - interval(pcp)[1];
  const age = j.domestic_2021.threshold_years;
  const olderRange=j.late.analytic_age_groups[1].printed_range_years;
  function accepted(relation, threshold, x) {
    if(relation===">") return x>threshold;
    if(relation===">=") return x>=threshold;
    if(relation==="<") return x<threshold;
    throw new Error("unknown comparator");
  }
  const A=j.late.analytic_age_groups[1], B=j.domestic_2021;
  const m={
    pacs:{
      domestic_control_DFS_percent:cncp/10, original_control_DFS_percent:pcp/10,
      printed_difference_pp:(cncp-pcp)/10,
      rounding_intervals_percent:{domestic:interval(cncp).map(v=>v/100),original:interval(pcp).map(v=>v/100)},
      separation_lower_pp:gap/100,
      absolute_arm_differences_pp:{domestic:(cn.DFS.percent_in_tenths_of_pp[0]-cncp)/10,original:(src.DFS.percent_in_tenths_of_pp[0]-pcp)/10},
      positive_controls:{active_arm_DFS:cn.DFS.percent_in_tenths_of_pp[0]===src.DFS.percent_in_tenths_of_pp[0], DFS_p:cn.DFS.printed_p===src.DFS.p_adjusted, OS_both_arms:eq(cn.OS.percent_in_tenths_of_pp,src.OS.percent_in_tenths_of_pp), OS_p:cn.OS.printed_p===src.OS.p_adjusted},
      journal_volume_equal:cn.vol===src.vol, pages_equal:eq(cn.pp,src.pp), issues:[cn.issue,src.issue]
    },
    us9735:{
      original_n:sum(j.first.arm_counts), late_n:sum(j.late.arm_counts),
      journal_narrative_reference_and_original:[j.domestic_2009.stated_2006_journal,j.domestic_2009.ref9.journal,j.first.journal],
      dfs_first_late_p:[j.first.DFS.p,j.late.DFS.p], os_first_late_p:[j.first.OS.p,j.late.OS.p],
      dfs_late_domestic_control:eq(B.cited_dfs_percent,j.late.DFS.percent)&&B.cited_dfs_p===j.late.DFS.p,
      same_threshold:age===A.threshold_years, published_minimum_of_older_group:olderRange[0],
      threshold_65_satisfies_formal_group:accepted(A.relation,A.threshold_years,age),
      threshold_65_satisfies_domestic_older_label:accepted(B.relation,B.threshold_years,age)
    }
  };
  if(m.us9735.original_n!==j.first.population || m.us9735.late_n!==j.first.population ||
    gap!==10 || m.pacs.printed_difference_pp!==0.2 || !m.pacs.pages_equal ||
    !m.us9735.dfs_late_domestic_control || !m.us9735.threshold_65_satisfies_formal_group ||
    m.us9735.threshold_65_satisfies_domestic_older_label ||
    Object.values(m.pacs.positive_controls).some(x=>!x)) throw Error("Aggregate verification failed");
  return m;
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v), null, 2) + "\n");
