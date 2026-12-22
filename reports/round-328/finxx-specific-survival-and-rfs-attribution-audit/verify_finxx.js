function check(x) {
  const a=x.aligned_statistics;
  const assert=(p,m)=>{if(!p)throw new Error(m);};
  const eq=(u,v)=>JSON.stringify(u)===JSON.stringify(v);
  const total=x.study.randomized_groups.reduce((s,n)=>s+n,0);
  assert(total===x.study.randomized_total&&total===1500,"randomized");
  const s=a.shared_main_rfs_for_identity;
  assert(eq(s.cn,s.author2012)&&s.cn.median_followup_months===59,"version");
  const k=s.cn.events.reduce((m,n)=>m+n,0);
  assert(k===s.cn.qualified_events_total&&k===214&&eq(s.cn.five_year_rates_percent,[86.6,84.1]),"common counts");
  const t=a.contested_triplet;
  const strip=p=>[p.hr,p.ci,p.p];
  assert(eq(strip(t.cn),strip(t.author2012))&&eq(strip(t.cn),strip(t.ontario)),"same triplet");
  assert(t.cn.endpoint!==t.author2012.endpoint&&t.author2012.endpoint===t.ontario.endpoint,"endpoint labels");
  return {randomized_total:total,version_follow_up_months:59,rfs_events_sum:k,same_published_triplet:strip(t.cn),published_endpoint_labels:[t.cn.endpoint,t.author2012.endpoint]};
}
if(typeof require==="function"&&require.main===module)
  console.log(JSON.stringify(check(JSON.parse(require("node:fs").readFileSync(require("node:path").join(__dirname,"evidence.json"),"utf8")))));
