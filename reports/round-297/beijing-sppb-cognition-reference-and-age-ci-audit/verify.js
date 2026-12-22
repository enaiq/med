"use strict";
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const groups=x.published_groups,n=x.population.total_n;
const groupChecks=groups.map(g=>({...g,pct_exact:100*g.n/n,
  matches_published_dp2:(100*g.n/n).toFixed(2)===g.pct_dp2}));
const map=g=>groups.find(y=>y.id===g).n;
const publicationLabels=Object.entries(x.source_labels).map(([place,id])=>({place,id,published_group_n:map(id)}));
const a=x.table2_age, b=+a.log_coefficient_dp3,s=+a.standard_error_dp3;
const z=1.959963984540054, h=.0005;
const odds_ratio=+a.odds_ratio_dp3, [printedLower,printedUpper]=a.ci95_dp3.map(Number);
// Closed rounding intervals for reported B and SE; hence conservative endpoints.
const lower=[Math.exp(b-h-z*(s+h)),Math.exp(b+h-z*(s-h))];
const upper=[Math.exp(b-h+z*(s-h)),Math.exp(b+h+z*(s+h))];
const out={
 group_count_sum:groups.reduce((j,g)=>j+g.n,0),
 total_n:n,groupChecks,publicationLabels,
 ordinary_same_row_wald:{
  printed_or:odds_ratio,printed_ci:[printedLower,printedUpper],
  printed_or_below_printed_ci:odds_ratio<printedLower,
  exp_center_B:Math.exp(b),center_B_SE_ci:[Math.exp(b-z*s),Math.exp(b+z*s)],
  conditional_lower_range:lower,conditional_upper_range:upper,
  printed_lower_dp3_interval:[printedLower-h,printedLower+h],
  compatible_lower_rounding_intervals:Math.max(lower[0],printedLower-h)<=Math.min(lower[1],printedLower+h)
 }
};
console.log(JSON.stringify(out,null,2));
