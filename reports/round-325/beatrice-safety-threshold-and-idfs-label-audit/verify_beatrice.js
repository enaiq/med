function check(x) {
  const eq = (a,b) => JSON.stringify(a) === JSON.stringify(b);
  const insist = (ok, msg) => { if (!ok) throw new Error(msg); };
  const e = x.primary_endpoint, n = x.trial.randomized;
  const normalize = s => s.replace(/％/g, "%").replace(/·/g, ".");
  insist(x.sources[0].cited_doi === x.trial.doi && x.sources.every(s => s.direct), "identity/source");
  insist(n.A+n.B===n.total && n.total===2591, "randomized split");
  insist(eq(e.group_order,["A","B"]) && eq(e.cn_events,e.author_events) && eq(e.cn_events,[205,188]), "result count alignment");
  insist(e.cn_hr===e.author_hr && e.cn_p===e.author_p && eq(e.cn_three_year_percent,e.author_three_year_percent), "result estimate alignment");
  insist(e.cn_design==="DFS" && e.cn_results===e.author_design && e.author_design===e.author_results && e.author_design==="IDFS", "endpoint labels");
  const rows=x.quote_alignment.rows;
  insist(eq(rows.map(r=>r.cn_count),[2,4,3]) && eq(rows.map(r=>r.author_count),[2,4,3]), "safety count sequence");
  insist(rows.every(r=>normalize(r.cn_published_percent)==="0.5%" && normalize(r.author_published_percent)==="<0.5%"), "printed relations");
  return {randomized_total:n.total,paired_events:e.cn_events,design_and_results:[e.cn_design,e.cn_results,e.author_design,e.author_results],relation_differences:rows.length,same_published_safety_counts:rows.map(r=>r.author_count)};
}
if (typeof require === "function" && require.main === module)
  console.log(JSON.stringify(check(JSON.parse(require("node:fs").readFileSync(require("node:path").join(__dirname,"evidence.json"),"utf-8")))));
