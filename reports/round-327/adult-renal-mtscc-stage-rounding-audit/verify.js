"use strict";
const fs=require("node:fs");
const path=require("node:path");
const record=JSON.parse(fs.readFileSync(path.join(__dirname,"sources.json"),"utf8"));
const s=record.group_extract;
const sum=a=>a.reduce((x,y)=>x+y,0);
const pctRoundedInts=(n,d,places)=>Math.floor((2*n*100*10**places+d)/(2*d));
const percentText=(integer,places)=>(integer/10**places).toFixed(places)+"%";
const n=s.analysis_n;
if(!record.sources.some(x=>x.id===s.source_id) ||
   s.identified-s.excluded_after_review!==n ||
   sum(s.t_stage_table6.map(r=>r.n))!==n ||
   sum(s.t_stage_results.map(r=>r.n))!==n)throw Error("aggregate/source validation");
const byStage=new Map(s.t_stage_table6.map(r=>[r.stage,r]));
const groups=s.t_stage_results.map(row=>{
  const parts=row.components.map(k=>byStage.get(k));
  if(parts.some(x=>!x)||sum(parts.map(x=>x.n))!==row.n)throw Error("stage partition");
  const exactInt=pctRoundedInts(row.n,n,1), summedInts=sum(parts.map(x=>x.print_tenths_percent));
  const direct=percentText(exactInt,1), printed=percentText(row.print_tenths_percent,1);
  return {stage:row.stage,n:row.n,denominator:n,child_stages:row.components,
    printed_percent:printed,from_group_count:direct,from_printed_child_percents:percentText(summedInts,1),
    printed_minus_direct_percentage_points:(row.print_tenths_percent-exactInt)/10,
    printed_matches_summed_printed_children:row.print_tenths_percent===summedInts,
    printed_matches_direct_count:row.print_tenths_percent===exactInt};
});
const x={source_id:s.source_id,analysis_n:n,stage_children:s.t_stage_table6.map(r=>({
 stage:r.stage,n:r.n,printed_percent:percentText(r.print_tenths_percent,1),
 from_group_count:percentText(pctRoundedInts(r.n,n,1),1),
 printed_matches_direct_count:r.print_tenths_percent===pctRoundedInts(r.n,n,1)
})),stage_combinations:groups,aggregate_checks:{
 eligible_after_review:s.identified-s.excluded_after_review,
 sum_table6_children:sum(s.t_stage_table6.map(r=>r.n)),
 sum_results_parents:sum(s.t_stage_results.map(r=>r.n)),
 female_count:s.female_n,
 female_printed:percentText(s.female_print_tenths_percent,1),
 female_direct:percentText(pctRoundedInts(s.female_n,n,1),1),
 institutional_rcc_count:s.primary_rcc_n,
 institutional_share_printed:percentText(s.institution_share_print_hundredths_percent,2),
 institutional_share_direct:percentText(pctRoundedInts(n,s.primary_rcc_n,2),2)
}};
process.stdout.write(JSON.stringify(x,null,2)+"\n");
