// node verify.mjs > results.json
// Arithmetic on public group labels and displayed integer percentages.
const a={all:387,positive:97,positivePct:25,reportedGroups:[{n:68,published:19},{n:29,published:6}],secondGroupCounts:[16,10,3],
 studyCities:["Rawalpindi","Islamabad"],studyMonths:["2015-08","2016-03"],adultAgeLabel:">18",sexPct:[51.6,48.4],ageBin:[46,55],ageBinPct:33};
const b={all:387,positive:97,positivePct:25,reportedGroups:[{n:68,published:19},{n:29,published:6}],
 studyCities:["Rawalpindi","Islamabad"],studyMonths:["2015-08","2016-03"],adultAgeLabel:">18",sexPct:[51.6,48.4],ageBin:[46,55],ageBinPct:33};
const r=(x,k=8)=>+x.toFixed(k);
const p=(v,w)=>100*v/w;
const sum=x=>x.reduce((m,n)=>m+n,0);
const d=a.reportedGroups.map(x=>{
  const lo=p(x.n,x.published+.5),hi=p(x.n,x.published-.5);
  return {count:x.n,printed_integer_percent:x.published,percent_if_all:r(p(x.n,a.all)),percent_if_positive_group:r(p(x.n,a.positive)),
  open_closed_same_count_denominator_interval:[r(lo),r(hi)],candidate_integer_first_last:[Math.floor(lo)+1,Math.floor(hi)]};
});
const keys=Object.keys(b);
const result={first_article_public_data:a,later_article_public_fields:b,two_publications_exact_same_fields:keys.filter(k=>JSON.stringify(a[k])===JSON.stringify(b[k])),
  audited_counts:{parts_total:sum(a.reportedGroups.map(g=>g.n)),other_group_subtype_total:sum(a.secondGroupCounts),overall_pct:r(p(a.positive,a.all)),by_group:d,
  common_denominator_exists:Math.max(...d.map(g=>g.candidate_integer_first_last[0]))<=Math.min(...d.map(g=>g.candidate_integer_first_last[1]))}};
if(result.audited_counts.parts_total!==97||result.audited_counts.other_group_subtype_total!==29||result.audited_counts.common_denominator_exists||result.two_publications_exact_same_fields.length!==keys.length)throw Error("Published count check changed");
console.log(JSON.stringify(result,null,2));
