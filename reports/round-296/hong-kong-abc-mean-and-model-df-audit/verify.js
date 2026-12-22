"use strict";
const fs=require("node:fs"), path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {regression:v,abc_mean:m}=x;
const R=Number(v.r_squared_display), F=Number(v.f_display), k=v.predictor_count;
const loR=R-.0005, hiR=R+.0005, loF=F-.0005, hiF=F+.0005;
const f=(r,d)=>r*d/(k*(1-r));
const d=(r,fv)=>fv*k*(1-r)/r;
// Conservative closed rounding windows. These are arithmetic candidates, not reconstructed data.
const dfRange=[d(hiR,loF),d(loR,hiF)];
const dfs=[];
for(let z=Math.max(1,Math.ceil(dfRange[0]));z<=Math.floor(dfRange[1]);z++)dfs.push(z);
const conditions=[{role:"printed_second_df",df:v.printed_second_df},
  {role:"completed_n57_as_ols_n_with_intercept",df:x.cohort.completed-k-1},
  ...dfs.map(df=>({role:"rounding_compatible_df",df}))].map(g=>({...g,f_at_center_r2:f(R,g.df),
  f_range_allowing_r2_rounding:[f(loR,g.df),f(hiR,g.df)],
  sample_n_if_full_rank_ols_with_intercept:g.df+k+1}));
const front={results_mean:m.results.mean,table1_mean:m.table1.mean,discussion_mean:m.discussion.mean,
  absolute_display_gap:Number(Math.abs(m.results.mean-m.table1.mean).toFixed(1)),same_sd:m.results.sd===m.table1.sd&&m.table1.sd===m.discussion.sd};
const cum=v.ordinary_analysis_r2_changes.map((z,i)=>Number(v.ordinary_analysis_r2_changes.slice(0,i+1).reduce((a,b)=>a+b,0).toFixed(3)));
console.log(JSON.stringify({front,printed_f_range:[loF,hiF],dfRange,integer_df_candidates:dfs,conditions,
  cumulative_table_r2_changes:cum,table_r2_levels_match:cum.every((h,i)=>h===v.table2_r_squared_levels[i])},null,2));
