"use strict";
function check(e) {
  const {qualifying_count:c,randomized_denominators:n}=e.official_count;
  const rate=c.map((v,i)=>100*v/n[i]);
  const print=rate.map(v=>Number(v.toFixed(1)));
  const key=x=>JSON.stringify(x);
  const r={
    total_randomized:n.reduce((a,b)=>a+b,0),
    month:e.official_count.measurement_month,
    count_by_arm:c,
    percentages:rate.map(v=>Number(v.toFixed(4))),
    printed_percentages:print,
    matching_reference:e.domestic.reference.doi===e.original_conference.doi,
    matched_early_pfs:key(e.domestic.median_pfs_months)===key(e.original_conference.median_pfs_months),
    labels:[e.domestic.field_display,e.original_conference.endpoint]
  };
  if(r.total_randomized!==466||r.month!==12||key(n)!==key(e.trial.randomized)||
     key(print)!==key(e.domestic.percent)||key(print)!==key(e.original_conference.percent)||
     !r.matching_reference||!r.matched_early_pfs||r.labels[0]===r.labels[1])
    throw new Error("CANDOR published cross-check failed");
  return r;
}
if (typeof module !== "undefined" && typeof require === "function" && require.main === module) {
  const fs=require("node:fs");
  const path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
