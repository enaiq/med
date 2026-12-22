// node verify.mjs — published aggregate inputs only.
const ds=[1.74,1.21,1.48,1.17], means=[10.33,8.71,6.99,5.37], s=6.78;
const dx=(d)=>.5*10**(-d);
const fixed=(x,d=6)=>Number(x.toFixed(d));
const sum=(v)=>v.reduce((x,y)=>x+y,0);
const mean=[["table_1",31.40,2],["table_4",31.379,3],["discussion",31.43,2]];
const intervals=mean.map(([place,x,d])=>({place,shown:x,digits:d,range:[fixed(x-dx(d)),fixed(x+dx(d))]}));
const sorted=[...intervals].sort((x,y)=>x.range[0]-y.range[0]);
const gaps=sorted.slice(1).map((x,i)=>fixed(x.range[0]-sorted[i].range[1]));
const vmax=[{label:"income_row_3001_6000",VIF_model_1:3.531,VIF_model_2:3.547},{label:"income_row_6001_10000",VIF_model_1:3.323,VIF_model_2:3.328}];
const upper=fixed(sum(ds.map(x=>x+dx(2)))), lower=fixed(s-dx(2));
console.log(JSON.stringify({
  cohort:{received:520,analyzed:509,retained_percent:fixed(509/520*100)},
  sd:{printed_domains:ds,printed_total:s,
    printed_domain_sd_sum:fixed(sum(ds)),
    rounded_domain_sd_sum_upper_bound_if_additive:upper,
    rounded_total_sd_lower_edge:lower,
    conservative_gap:fixed(lower-upper),
    domain_mean_sum_control:fixed(sum(means))},
  means:{display_intervals:intervals,gaps_sorted_by_mean:gaps},
  table_3:{printed_summary_boundary:3,printed_footnote_boundary:10,
    rows:vmax,selected_cells_above_summary_boundary:vmax.flatMap(x=>[x.VIF_model_1,x.VIF_model_2]).filter(x=>x>3).length},
},null,2));
