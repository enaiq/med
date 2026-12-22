"use strict";
const fs=require("node:fs");
const path=require("node:path");
const source=JSON.parse(fs.readFileSync(path.join(__dirname,"sources.json"),"utf8"));
const s=source.published_group;
const printed=s.followup_roles;
const mean=printed.find(x=>x.statistic==="mean");
const med=printed.find(x=>x.statistic==="median");
if(s.n!==9||!source.sources.find(r=>r.id===s.source_id)||!mean||!med||
    !printed.every(x=>x.value_months===med.value_months)||
    printed.filter(x=>x.range_months).length!==2||
    !printed.filter(x=>x.range_months).every(x=>x.range_months.join()===mean.range_months.join()))throw Error("published fields");
const [lo,hi]=mean.range_months;
const m=med.value_months;
const other=(s.n-3)/2;
const minLower=other*lo,maxLower=other*m,minUpper=other*m,maxUpper=other*hi;
const fixed=lo+m+hi;
const minSum=fixed+minLower+minUpper;
const maxSum=fixed+maxLower+maxUpper;
const required=mean.value_months*s.n;
const output={source_id:s.source_id,n:s.n,printed,compatibility_check:{
 assumption:"9 equally weighted complete times; exact stated endpoints; ordinary median and arithmetic mean.",
 fixed_contribution_months:fixed,
 lower_interior_group_sum_range_months:[minLower,maxLower],
 upper_interior_group_sum_range_months:[minUpper,maxUpper],
 overall_sum_range_months:[minSum,maxSum],
 conventional_mean_range_months:[minSum/s.n,maxSum/s.n],
 required_overall_sum_months:required,
 compatible:required>=minSum&&required<=maxSum
}};
process.stdout.write(JSON.stringify(output,null,2)+"\n");
