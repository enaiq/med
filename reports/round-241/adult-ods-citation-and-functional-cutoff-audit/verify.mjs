// node verify.mjs; all data below are public aggregate fields.
const ref={label_order:["pontine only","combined","extrapontine only"],n:58,counts:[27,18,13]};
const printed={label_order:["combined","pontine only","extrapontine only"],pcts:[50,30,20]};
const pct=(k,n)=>+(100*k/n).toFixed(9);
const calc=printed.label_order.map((name,i)=>{
 const n=ref.counts[ref.label_order.indexOf(name)],percent=pct(n,ref.n);
 return {label:name,source_n:n,source_pct:percent,beijing_pct:printed.pcts[i],
   rounded_to_nearest_ten_percentage_points:10*Math.round(percent/10)};
});
const mayo={screened:51,excluded:27,n:24,discharge_favorable:10,latest_favorable:15,mrs3:4,dead:5};
const out={
 citable_category_order:{source_counts_own_order:ref.counts,compared:calc,
   published_equals_first_two_swapped_coarse_percent:
   [calc[1],calc[0],calc[2]].map(x=>x.rounded_to_nearest_ten_percentage_points).join()===printed.pcts.join()},
 beijing_age_range:[30,68],beijing_male_pct:pct(5,8),
 mayo:{n_from_flow:mayo.screened-mayo.excluded,discharge_favorable_pct:pct(mayo.discharge_favorable,mayo.n),
   latest_favorable_pct:pct(mayo.latest_favorable,mayo.n),latest_mrs_gt_2_n:mayo.mrs3+mayo.dead,
   latest_mrs_gt_3_n:mayo.dead,latest_mrs_gt_2_pct:pct(mayo.mrs3+mayo.dead,mayo.n),
   latest_mrs_gt_3_pct:pct(mayo.dead,mayo.n),
   latest_threshold_gap_percentage_points:pct(mayo.mrs3,mayo.n)}
};
if(!out.citable_category_order.published_equals_first_two_swapped_coarse_percent||
 ref.counts.reduce((a,b)=>a+b,0)!==ref.n||
 mayo.latest_favorable+mayo.mrs3+mayo.dead!==mayo.n||out.mayo.latest_mrs_gt_2_n!==9)
 throw Error("Aggregate replay");
console.log(JSON.stringify(out,null,2));
