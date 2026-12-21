// Replay of publicly printed numbers, without any row-level records.
function prec(x,d=11){return Number(x.toPrecision(d));}
const rows=[
 {field:"nodal_metastasis_at_initial_diagnosis",prose_claimed_univariate:[2.260,1.021,5.007],table_univariate:[13.877,6.830,28.195],table_multivariable:[2.260,1.021,5.007]},
 {field:"Ki67_public_clinical_column",prose_claimed_univariate:[1.036,1.020,1.052],table_univariate:[1.056,1.042,1.071],table_multivariable:[1.036,1.020,1.052]},
 {field:"histological_differentiation",prose_claimed_univariate:[2.274,1.063,4.865],table_univariate:[7.878,4.486,13.832],table_multivariable:[2.274,1.063,4.865]},
 {field:"orbital_involvement",prose_claimed_univariate:[4.764,1.436,15.803],table_univariate:[2.840,.883,9.135],table_multivariable:[4.764,1.436,15.803]},
 {field:"conjunctival_pagetoid_infiltration",prose_claimed_univariate:[2.100,1.058,4.167],table_univariate:[8.532,4.842,15.034],table_multivariable:[2.100,1.058,4.167]}
];
const matchingFields=col=>rows.reduce((sum,r)=>sum+r[col].filter((x,i)=>x===r.prose_claimed_univariate[i]).length,0);
function erfc(x){
 const h=12/4096,f=(v)=>Math.exp(-v*v);
 let s=f(x)+f(x+12);
 for(let i=1;i<4096;i++)s+=(i%2?4:2)*f(x+h*i);
 return 2*h*s/(3*Math.sqrt(Math.PI));
}
function wald(hr,lo,hi){
 const se=Math.log(hi/lo)/(2*1.96), z=Math.abs(Math.log(hr))/se;
 return {printed_hr:hr,printed_interval:[lo,hi],
    geometric_centre:prec(Math.sqrt(lo*hi)),se_if_symmetric_log_wald:prec(se),
    p_using_point_and_width_if_ordinary_two_sided_wald:prec(erfc(z/Math.sqrt(2)))};
}
const infiltrationIntervals={
 abstract:wald(2.100,1.0058,4.167),
 prose_and_multivariable_table:wald(2.100,1.058,4.167),
 table_multivariable_p:.034
};
const intervalResults={
 internal_auc_result_text:[.851,.731,.917],
 internal_auc_table4:[.851,.731,.971],
 internal_auc_upper_difference:prec(.971-.917),
 upper_difference_lower_bound_allow_each_three_decimal_rounding:prec(.9705-.9175),
 ci_arithmetic_centres:{text:prec((.731+.917)/2),table:prec((.731+.971)/2)}
};
function matches(k,d,milli){
 return 2000*k>=(2*milli-1)*d&&2000*k<(2*milli+1)*d;
}
function fits(n,sens,spec){
 const answers=[];
 for(let pos=1;pos<n;pos++){
   const neg=n-pos;
   for(let tp=0;tp<=pos;tp++)if(matches(tp,pos,sens))
     for(let tn=0;tn<=neg;tn++)if(matches(tn,neg,spec))
       answers.push({pos,neg,tp,fn:pos-tp,tn,fp:neg-tn});
 }
 return {n,sensitivity_milli:sens,specificity_milli:spec,answers};
}
const thresholds={
 train:fits(216,941,890),internal:fits(88,722,886),
 external:fits(87,806,893),TNM_full_primary:fits(304,538,488)
};
const main={n:304,events:52,
 raw_recurrence_percent:prec(100*52/304),
 minimum_raw_percent_if_same_52_with_any_n_at_most_391:prec(100*52/391),
 one_year_RFS_percent:88.3,one_year_RFS_complement_percent:prec(100-88.3),discussion_percent:11.7,
 full_count_one_decimal_11_7_possible_numerators:Array.from({length:305},(_,i)=>i).filter(i=>(2*117-1)*304<=2000*i&&2000*i<(2*117+1)*304),
 mortality_control_percent:prec(100*3/304)
};
const inscopeTNM=thresholds.TNM_full_primary.answers.filter(x=>x.pos===main.events);
if(matchingFields("table_multivariable")!==15||matchingFields("table_univariate")!==0||
   ["train","internal","external"].some(k=>thresholds[k].answers.length!==1)||
   thresholds.train.answers[0].pos+thresholds.internal.answers[0].pos!==main.events||
   inscopeTNM.length!==1||main.one_year_RFS_complement_percent!==main.discussion_percent)
   throw Error("Aggregate checks differ");
console.log(JSON.stringify({source:"10.1002/cam4.6126",
 comparison_Cox:{rows,matching_triplet_fields_of_15:{multivariable:matchingFields("table_multivariable"),univariate:matchingFields("table_univariate")},infiltration_intervals:infiltrationIntervals},
 discrimination_interval:intervalResults,recurrence:main,
 fixed_workpoint_thresholds_if_unweighted_binary:{...thresholds,TNM_conditioning_on_documented_52:inscopeTNM}},null,2));
