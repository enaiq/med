// Public clinical aggregate reproduction only. Run offline: node verify.mjs
function assert(b,s){if(!b) throw Error(s);}
function pNormal(z) {
 const x=Math.abs(z)/Math.sqrt(2);
 let v=x,s=x;
 for(let i=1;i<80;i++){v*=-x*x/i;s+=v/(2*i+1);}
 return 1-2*s/Math.sqrt(Math.PI);
}
function moments(na,nb,ma,mb,sa,sb) {
 const N=na+nb;
 return [(na*ma+nb*mb)/N,
  Math.sqrt(((na-1)*sa*sa+(nb-1)*sb*sb+(na*nb/N)*(ma-mb)**2)/(N-1))];
}
function envelope(ma,mb,sa,sb,pa,ps) {
 const combos=[];
 for(const a of [-.005,.005])for(const b of [-.005,.005])
  for(const c of [-.005,.005])for(const d of [-.005,.005])
   combos.push(moments(21,10,ma+a,mb+b,sa+c,sb+d));
 const w=[0,1].map(i=>[Math.min(...combos.map(x=>x[i])),Math.max(...combos.map(x=>x[i]))]);
 return {n:[21,10,31], printed_mean_SD_by_col:[[ma,sa],[mb,sb],[pa,ps]], 
  calculated: moments(21,10,ma,mb,sa,sb),
  bounds_allowing_rounding:w,
  printed_total_rounding_box:[[pa-.005,pa+.005],[ps-.005,ps+.005]],
  marginal_ranges_intersect_print:[pa,ps].map((x,i)=>Math.max(x-.005,w[i][0])<=Math.min(x+.005,w[i][1]))};
}
const a={
 received_iRBD:344,final_iRBD:263,received_controls:256,final_controls:243,
 converted:52,original_packed_integer_percent:20,
 later_citation_printed_iRBD_while_quoting_20_percent:344,
 crude_percent_of_sent:100*52/344,crude_percent_of_analyzed:100*52/263
};
const c={
 baseline_iRBD:31,healthy_controls_baseline:33,removed_or_censored_by_loss:3,
 text_followed:28, observed_events:10,coarse_event_subtypes:[6,3,1],
 table_label_nonconverters:21,text_implied_followed_without_recorded_conversion:28-10,
 text_pairwise_baseline_z:-2.607,text_pairwise_p:0.09,
 two_sided_standard_normal_p_from_z:pNormal(-2.607),
 all_three_groups_table1_p:"<.01"
};
const age=envelope(67.75,71.43,6.59,6.65,68.87,6.68);
const rbdq=envelope(57.57,58.00,16.59,19.78,57.71,17.35);
assert(a.crude_percent_of_analyzed.toFixed(0)==="20"&&a.crude_percent_of_sent.toFixed(0)==="15","Translated denominator");
assert(c.baseline_iRBD-c.removed_or_censored_by_loss===c.text_followed &&
 c.table_label_nonconverters-c.text_implied_followed_without_recorded_conversion===3,
 "Separate baseline and observed-followup counts");
assert(c.two_sided_standard_normal_p_from_z.toFixed(3)==="0.009","Two-sided normal");
assert(!age.marginal_ranges_intersect_print.some(Boolean)&&rbdq.marginal_ranges_intersect_print.every(Boolean),"Group moment checks");
console.log(JSON.stringify({arnaldi_source_and_cen_citation:a,cen_design_and_comparison:c,age,baseline_RBDQ_aggregate_control:rbdq},null,2));
