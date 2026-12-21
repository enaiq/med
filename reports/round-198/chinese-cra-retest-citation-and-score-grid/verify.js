"use strict";
const fs=require("node:fs");
const path=require("node:path");
const {target:t,reference:s}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function grid(q,n) {
 const v=Math.round(q*100), a=[];
 for(let k=n;k<=5*n;k++)if((2*v-1)*n<=200*k&&200*k<(2*v+1)*n)a.push(k);
 return a;
}
const complete=t.domains.map(d=>({key:d.key,items:d.items,min_sum_candidates:grid(d.min,d.items),max_sum_candidates:grid(d.max,d.items)}));
const d=t.domains.find(d=>d.key==="financial");
const n=t.n,m=t.ordinary_model;
const mean=d=>d.direction==="reverse"?6-d.mean:d.mean;
const weighted=t.domains.reduce((ss,d)=>ss+d.items*mean(d),0)/t.domains.reduce((s,d)=>s+d.items,0);
const equal=t.domains.reduce((ss,d)=>ss+mean(d),0)/t.domains.length;
const totals={
 source_ICC:{n_retest:s.retest_n,subscale_with_below_quoted_threshold:s.test_retest_icc_order.filter((v,i)=>s.icc[i]<t.threshold_quoted_icc),number_at_or_above_quoted_threshold:s.icc.filter(v=>v>=t.threshold_quoted_icc).length,minimum:Math.min(...s.icc),threshold_minus_original_min:t.threshold_quoted_icc-Math.min(...s.icc)},
 complete_score_grid:complete,
 financial_max_ordinary_partial_score_grid:Array.from({length:d.items},(_,i)=>({effective_items:i+1,sum_candidates:grid(d.max,i+1)})),
 total_average_secondary:{all_items_equal_weight:weighted,all_items_two_place_rounding_conservative_window:[weighted-.005,weighted+.005],five_domain_means_equal_weight:equal,printed:t.printed_total_mean},
 population_percent:{denominator:n,from_counts:t.patient_religion_n.map(x=>100*x/n),printed:t.patient_religion_percent,sum_count:t.patient_religion_n.reduce((a,b)=>a+b,0),sum_printed_pct:t.patient_religion_percent.reduce((a,b)=>a+b,0)},
 positive_controls:{complete_triplets_endpoint_compatible:complete.reduce((k,d)=>k+Number(d.min_sum_candidates.length>0)+Number(d.max_sum_candidates.length>0),0),reference_completion_pct:100*s.completed_n/s.recruited_n,separate_exploration_confirmatory_halves_n:s.exploratory_n+s.confirmatory_n,reference_CFA_ordinary_RMSEA:[s.old_chi_square,s.new_chi_square].map(x=>Math.sqrt((x/s.model_df-1)/(s.confirmatory_n-1))),target_OLS_R2_from_F:m.F*m.df1/(m.F*m.df1+m.df2)}
};
console.log(JSON.stringify(totals,null,2));
