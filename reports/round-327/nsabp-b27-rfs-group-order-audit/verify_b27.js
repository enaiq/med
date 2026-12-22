function check(x) {
  const e=x.aligned_indicators;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  function must(ok, text) { if (!ok) throw new Error(text); }
  must(e.randomized_total.portal===2411 && e.randomized_total.author===2411,"same trial count");
  must(e.arm_correspondence.A==="I" && e.arm_correspondence.B==="II" && e.arm_correspondence.C==="III","arm alignment");
  must(eq(e.five_year_dfs.portal,e.five_year_dfs.author) && eq(e.five_year_dfs.author,[72,67]),"adjacent DFS control");
  const r=e.five_year_rfs;
  must(eq(r.portal_printed_sequence,[...r.author_ii_i].reverse()) && eq(r.author_ii_i,[74,69]),"printed RFS sequence");
  must(r.p_portal===0.03 && r.p_author===0.03,"matching comparison P");
  return {published_trial_total:2411,dfs_control_B_then_A:e.five_year_dfs.author,author_RFS_B_then_A:r.author_ii_i,conference_news_RFS_print_order:r.portal_printed_sequence,p:r.p_author,author_percentage_point_difference_B_minus_A:r.author_ii_i[0]-r.author_ii_i[1]};
}
if (typeof require==="function" && require.main===module)
  console.log(JSON.stringify(check(JSON.parse(require("node:fs").readFileSync(require("node:path").join(__dirname,"evidence.json"),"utf8")))));
