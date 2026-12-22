"use strict";
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const z=x.printed_report, [min,max]=z.integer_total;
const grid=Array.from({length:max-min+1},(_,j)=>min+j);
const window=(s,b)=>s>=b[0]&&s<=b[1];
const misses=(g,bands)=>g.filter(s=>Object.values(bands).every(v=>!window(s,v)));
const eligible=grid.filter(s=>s<z.published_enrollment_upper_exclusive);
const results={
 all_integer_totals:grid.length,
 eligible_integer_totals:eligible.length,
 printed_target_unassigned_totals:misses(grid,z.bands),
 printed_target_unassigned_eligible_totals:misses(eligible,z.bands),
 other_printed_classifications:x.same_journal_comparators.map(r=>({key:[r.year,r.volume,r.issue].join("-"),unassigned:misses(grid,r.bands),printed_class_for_17:Object.keys(r.bands).filter(k=>window(17,r.bands[k]))})),
 printed_severity_totals:z.printed_severity_counts.map(q=>({printed_n:q.n,printed_bands_sum:q.mild+q.moderate+q.severe})),
 citation_same_title:x.citation.cited_title===x.citation.catalogue_title
};
console.log(JSON.stringify(results,null,2));
