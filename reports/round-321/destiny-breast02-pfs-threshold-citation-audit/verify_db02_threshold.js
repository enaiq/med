"use strict";
// Verify the bounded decimal and clinical publication labels, not a test statistic.
function check(x) {
  const d=x.fields.domestic,a=x.fields.author;
  const match=d.citationNumber===46&&d.endpoint===a.endpoint&&JSON.stringify(d.medianMonths)===JSON.stringify(a.medianMonths);
  const counts=a.rand.reduce((s,v)=>s+v,0);
  if(!match||counts!==a.total||counts!==a.analysisTotal||d.operator!=="<"||a.operator!=="<") throw Error("Publication fields changed");
  const pd=Number(d.threshold),pa=Number(a.threshold);
  if(pd!==0||pa!==0.0001||!Number.isFinite(pd)||!Number.isFinite(pa)) throw Error("Printed threshold changed");
  return {endpoint_match:match,same_printed_medians_months:a.medianMonths,randomized_and_full_analysis_total:counts,
    printed_strict_bound:pd,author_printed_strict_bound:pa,domestic_interval_in_zero_to_one:null,author_interval_in_zero_to_one:"[0, 0.0001)"};
}
if(typeof module!=="undefined"&&require.main===module) {
  const fs=require("node:fs"),path=require("node:path");
  process.stdout.write(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2)+"\n");
}
