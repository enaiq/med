'use strict';
const fs = require('node:fs');
const path = require('node:path');
const A = require('node:assert/strict');
const x = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const c=x.zhongnan_2023, w=x.wenzhou_2026;
const ch=.5*10**(-w.coefficient_decimals), ph=.5*10**(-w.prediction_decimals);
const near=(a,b)=>Math.abs(a-b)<1e-9;
const half=(x,y)=>(x+y)/2;
const sum=a=>a.reduce((i,j)=>i+j,0);
const g=w.table6_prediction_rows_by_fcti_level_cols_by_duration;
const D=g[0].map((v,i)=>v-g[2][i]);
const slopes=[w.reported_simple_slopes.short,w.reported_simple_slopes.long];
const strip=(delta,coef)=>[(delta-2*ph)/(2*(Math.abs(coef)+ch)),(delta+2*ph)/(2*(Math.abs(coef)-ch))];
const impliedSD=[strip(D[0],slopes[0]),strip(D[2],slopes[1])];
const center=half(...slopes), slopesAvg=[center-ch,center+ch];
const fctiMain=[w.table5_fcti_main-ch,w.table5_fcti_main+ch];
const fctiSD=D[1]/(2*Math.abs(w.table5_fcti_main));
const wSD=(g[1][2]-g[1][0])/(2*w.table5_duration_main);
const gridMixed=g[2][2]-g[2][0]-g[0][2]+g[0][0];
const gridHalfChecks={
  three_rows:g.map(q=>near(q[1],half(q[0],q[2]))),
  three_columns:g[0].map((_,i)=>near(g[1][i],half(g[0][i],g[2][i])))
};
const z=w.table4_ordinary_check;
const r2=z.F*z.numerator_df/(z.F*z.numerator_df+z.residual_df);
const ce=.5*10**(-c.effect_print_decimal);
const pp=.5*10**(-c.percent_print_decimal);
const out={
  local_table4:{
    exposure_name_disagrees:c.title_and_methods_exposure!==c.table4_predictor_A_footnote,
    complete_fcti_domain_means_sum:sum(c.fcti_domains_means),
    indirect_paths_total:sum(c.table4_mediated_paths),
    indirect_paths_difference:c.table4_mediated_paths[0]-c.table4_mediated_paths[1],
    if_denominator_is_table4_total_indirect:{
      nominal_path_shares_pct:c.table4_mediated_paths.map(v=>100*v/c.table4_indirect_total),
      broad_rounded_path_shares_pct:c.table4_mediated_paths.map(v=>[100*(v-ce)/(c.table4_indirect_total+ce),100*(v+ce)/(c.table4_indirect_total-ce)]),
      printed_effect_shares_pct:c.prose_mediation_share_percent,
      upper_printed_percentage_endpoints:c.prose_mediation_share_percent.map(p=>p+pp)
    }
  },
  wenzhou_table5_table6:{
    slope_midpoint_nominal:center,
    slope_midpoint_rounding_including_endpoints:slopesAvg,
    table5_fcti_main_rounding_including_endpoints:fctiMain,
    low_middle_high_fcti_predicted_burden_deltas:D,
    common_fcti_sd_from_two_extreme_columns_allowed:impliedSD,
    middle_column_fcti_sd_if_using_table5_fcti_beta:strip(D[1],w.table5_fcti_main),
    grid_positive_controls:{
      row_and_column_midpoints:gridHalfChecks,
      nominal_fcti_sd_using_table5_beta_and_middle_column:fctiSD,
      nominal_duration_sd_using_table5_beta_and_middle_row:wSD,
      nominal_interaction_using_table5_main_betas_and_grid:gridMixed/(4*fctiSD*wSD),
      ordinary_r2_from_daily_time_table4_F_and_df:r2
    }
  }
};
A.equal(out.local_table4.exposure_name_disagrees,true);
A.ok(near(out.local_table4.complete_fcti_domain_means_sum,c.fcti_total_mean));
A.ok(near(out.local_table4.indirect_paths_total,c.table4_indirect_total));
A.ok(near(out.local_table4.indirect_paths_difference,c.table4_indirect_difference));
for(let i=0;i<2;i++)A.ok(out.local_table4.if_denominator_is_table4_total_indirect.broad_rounded_path_shares_pct[i][0]>c.prose_mediation_share_percent[i]+pp);
A.ok(fctiMain[1]<slopesAvg[0]);
A.ok(impliedSD[1][1]<impliedSD[0][0]);
A.ok(gridHalfChecks.three_rows.every(Boolean)&&gridHalfChecks.three_columns.every(Boolean));
A.equal(+r2.toFixed(3),z.R2);
process.stdout.write(JSON.stringify(out,null,2)+'\n');
