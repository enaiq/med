// Run: node verify.mjs. Only published aggregate numbers, no external input.
const n = 291, recruited = 300, pct = (a,b) => 100*a/b;
const digits = (x,p=6) => Number(x.toFixed(p));
const education = [112,78,79,22], printedTextCount = 58;
const pctLo = (11.2-.05)*n/100, pctHi = (11.2+.05)*n/100;
const numerator = Array.from({length:n+1},(_,i)=>i).filter(i=>i>=pctLo && i<pctHi);
const f = (n,k,r2) => r2/(1-r2)*(n-k-1)/k;
const inv = (n,k,F) => k*F/(n-k-1+k*F);
const fits = [
  { outcome:"self_management_first", k:7, r:.51, r2:.26, F:14.21 },
  { outcome:"behavioral_decision_making", k:7, r:.41, r2:.17, F:14.98 },
  { outcome:"self_management_last", k:8, r:.56, r2:.32, F:16.28 },
].map(x => {
  const impliedR2=inv(n,x.k,x.F), impliedR=Math.sqrt(impliedR2);
  return {...x, ordinary_f_from_displayed_r2:digits(f(n,x.k,x.r2)),
    conservative_global_f_ceiling_at_n291:digits(f(n,x.k,x.r2+.005)),
    joint_r_and_r2_f_ceiling_at_n291:digits(f(n,x.k,Math.min(x.r2+.005,(x.r+.005)**2))),
    implied_r2_at_displayed_f:digits(impliedR2), implied_r_at_displayed_f:digits(impliedR),
    implied_r2_rounds_to_printed:digits(impliedR2,2)===x.r2, implied_r_rounds_to_printed:digits(impliedR,2)===x.r};
});
console.log(JSON.stringify({
  cohort:{n,recruited,included_percent:pct(n,recruited)},
  education:{text_count:printedTextCount,text_percent:11.2,table_counts:education,table_sum:education.reduce((s,x)=>s+x,0),
    text_count_over_n_percent:digits(pct(printedTextCount,n)),table_count_over_n_percent:digits(pct(education[3],n)),
    numerator_interval_for_11_2_percent:[digits(pctLo),digits(pctHi)],compatible_integer_numerators:numerator},
  four_group_rank_statistic:{printed:-.010,ordinary_H_lower_bound:0,printed_rounding_upper_edge:-.0095},
  global_ols:fits,
},null,2));
