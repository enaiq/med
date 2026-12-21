"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")),m=x.nanjing,t=x.plos2015;
const DP=s=>String(s).includes(".")?String(s).split(".")[1].length:0;
// Use thousandths; reporting precision is at most two decimals.
const val=s=>{const q=String(s).split(".");return Number(q[0])*1000+Number((q[1]||"").padEnd(3,"0"));};
const win=s=>{const a=val(s),h=500/10**DP(s);return[a-h,a+h];};
const sum=a=>a.reduce((p,q)=>p+q,0);
const s=m.reported_domains.map(z=>z.mean),v=s.map(val),wins=s.map(win);
const hi=val(m.printed_mean_range_in_results[1]),lo=val(m.printed_mean_range_in_results[0]);
const sumInt=sum(v),tWindow=win(m.printed_total_mean);
const maxwin=[Math.max(...wins.map(z=>z[0])),Math.max(...wins.map(z=>z[1]))];
const bound=win(m.printed_mean_range_in_results[1])[0]-maxwin[1];
const lowwin=[Math.min(...wins.map(z=>z[0])),Math.min(...wins.map(z=>z[1]))];
const sumwin=[sum(wins.map(z=>z[0])),sum(wins.map(z=>z[1]))];
const pct=100*t.complete_dyads/t.recruited_dyads;
const checks={
 five_listed_domain_means_sum:sumInt/1000,
 printed_total_mean:val(m.printed_total_mean)/1000,
 printed_total_mean_matches_displayed_sum:sumInt===val(m.printed_total_mean),
 observed_range_of_printed_domain_means:[Math.min(...v)/1000,Math.max(...v)/1000],
 range_printed_in_abstract:m.printed_mean_range_in_abstract.map(v=>val(v)/1000),
 range_printed_in_results:[lo/1000,hi/1000],
 upper_endpoint_exactly_equals_printed_total_plusminus_field:hi===val(m.printed_total_plusminus_field),
 difference_between_printed_upper_and_max_of_list: (hi-Math.max(...v))/1000,
 conservative_upper_endpoint_disjoint_by_at_least:bound/1000,
 max_of_printed_domain_means_rounded_interval:maxwin.map(q=>q/1000),
 min_of_printed_domain_means_rounded_interval:lowwin.map(q=>q/1000),
 same_linear_total_if_shared_definition:{sum_rounding_interval:sumwin.map(q=>q/1000),total_rounding_interval:tWindow.map(q=>q/1000)},
 taiyuan_formal_design_context:{n:t.recruited_dyads,complete_n:t.complete_dyads,pct,n_items:t.n_items,unweighted_total_domain:[t.n_items*t.item_score_range[0],t.n_items*t.item_score_range[1]]}
};
if(checks.five_listed_domain_means_sum!==44.33 || bound!==7990 || Math.max(...v)!==12130 || !checks.upper_endpoint_exactly_equals_printed_total_plusminus_field || JSON.stringify(checks.range_printed_in_abstract)!==JSON.stringify(checks.range_printed_in_results) || pct!==84)throw Error("published field recomputation changed");
console.log(JSON.stringify(checks,null,2));
