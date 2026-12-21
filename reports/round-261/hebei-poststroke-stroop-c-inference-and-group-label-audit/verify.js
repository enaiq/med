"use strict";
// Verify only published group statistics. Run: node verify.js
const fs=require("node:fs"),path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const G=I.study,F=I.table1_time,E=I.table1_error_positive_control,T=I.table3,R=I.text;
const n=F.group_n.reduce((a,b)=>a+b,0), d=F.group_n.length-1,nu=n-F.group_n.length;
const r=x=>+x.toFixed(10), hf=.5*10**(-F.F_decimals), he=.5*10**(-E.H_decimals), hp=.5*10**(-E.printed_p_decimals), hm=.5*10**(-T.median_decimals);
if(d!==2||E.df_chisq_approximation!==2)throw Error("Two-DF shortcut needs two numerator/rank degrees of freedom");
const pf=(f,df)=>Math.exp(-df/2*Math.log1p(2*f/df));
const err=(x)=>Math.exp(-x/2);
function medCandidates(n,m,h){
  const step=(n%2===0)?.5:1,lo=Math.ceil((m-h)/step),hi=Math.floor((m+h)/step);
  return {n,ordinary_median_step:step,compatible_display_grid_values:Array.from({length:Math.max(0,hi-lo+1)},(_,i)=>(lo+i)*step)};
}
const results={
  study_flow:{as_printed:[G.n_recruited,G.n_lost_followup,G.n_at_month_6],recomputed_followup:G.n_recruited-G.n_lost_followup,n_three_groups:n,common_baseline_lt_26:G.n_baseline_below_26_common_comparison},
  time_F:{
    statistic:F.F,ordinary_complete_df:[d,nu],p_from_print_F:r(pf(F.F,nu)),
    p_window_from_rounded_F:[r(pf(F.F+hf,nu)),r(pf(F.F-hf,nu))],
    common_lower_bound_for_all_positive_denominator_df_at_two_numerator_df:r(Math.exp(-(F.F+hf))),
    printed_p:F.p_print,ordinary_upper_tail_compatible:pf(F.F+hf,nu)<F.alpha_as_printed_inequality
  },
  within_table_error_H_positive_control:{
    H:E.H,p_under_df2_chi_square_approximation:r(err(E.H)),p_window_from_rounded_H:[r(err(E.H+he)),r(err(E.H-he))],
    printed_p:E.printed_p,rounding_compatible:err(E.H+he)<=E.printed_p+hp&&err(E.H-he)>=E.printed_p-hp
  },
  r2_role:{
    as_text:{R2:R.r2_count,NR2:R.nr2_count},as_table:T.n_labeled,
    text_recovery_rate_fraction:r(R.r2_count/(R.r2_count+R.nr2_count)),
    conditional_fraction_of_table_total_if_treating_its_r2_cell_as_recovery:r(T.n_labeled.R2/(T.n_labeled.R2+T.n_labeled.NR2))
  },
  r2_error_median:{
    displayed:T.r2_median_print,display_interval:[r(T.r2_median_print-hm),r(T.r2_median_print+hm)],
    lattice_compatibility_using_printed_table_n:medCandidates(T.n_labeled.R2,T.r2_median_print,hm),
    lattice_compatibility_using_text_n:medCandidates(R.r2_count,T.r2_median_print,hm)
  }
};
console.log(JSON.stringify(results,null,2));
