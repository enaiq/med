"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")),c=x.china,t=c.table3_thresholds;
const h=.0005;
function r(z){return Math.sqrt(Math.max(0,(z-1)/(c.n_CFA-1)));}
function fUpper(z,df1,df2){
 if(df1%2!==0)throw Error("requires even numerator df");
 const a=df2/2,b=df1/2,y=df2/(df2+df1*z);
 let w=1,S=1;
 for(let j=1;j<b;j++){w*=(a+j-1)*(1-y)/j;S+=w;}
 return y**a*S;
}
const classify=(v,good,acceptable)=>v>=good?"good":v>=acceptable?"acceptable":"below_acceptable";
const b=(v,[l,u])=>l<v&&v<u;
const mods=c.models.map(m=>({
 id:m.id,
 meets_methods_cfi_min:m.cfi>=c.analysts_methods_cfi_min,
 minimum_gap_to_methods_cfi_min:c.analysts_methods_cfi_min-(m.cfi+h),
 table3:{chi2_over_df:b(m.chi2_over_df,t.chi2_over_df.good)?"good":b(m.chi2_over_df,t.chi2_over_df.acceptable)?"acceptable":"below_acceptable",
 rmsea:m.rmsea<=t.rmsea.good[1]?"good":m.rmsea<t.rmsea.acceptable[1]?"acceptable":"below_acceptable",
 cfi:classify(m.cfi,t.cfi.good_min,t.cfi.acceptable_min),gfi:classify(m.gfi,t.gfi.good_min,t.gfi.acceptable_min),ifi:classify(m.ifi,t.ifi.good_min,t.ifi.acceptable_min)},
 rmsea_printed:m.rmsea,
 rmsea_from_standard_report_formula:r(m.chi2_over_df),
 rmsea_full_rounding_from_input:[r(m.chi2_over_df-h),r(m.chi2_over_df+h)],
 rmsea_displayed_endpoint_compatibility_whole_input:[r(m.chi2_over_df-h),r(m.chi2_over_df+h)].every(v=>Math.abs(v-m.rmsea)<h)
}));
const f=x.uk.f_pairs.map(a=>{
 const range=[fUpper(a.F+h,a.df1,a.df2),fUpper(a.F-h,a.df1,a.df2)];
 return {id:a.id,df:[a.df1,a.df2],printed_f:a.F,p_printed:a.p,
 p_recomputed:fUpper(a.F,a.df1,a.df2),full_f_rounding_p_range:range,
 intervals_overlap:Math.max(range[0],a.p-h)<=Math.min(range[1],a.p+h)};
});
if(c.n_EFA+c.n_CFA!==c.n_patient || mods[1].minimum_gap_to_methods_cfi_min<.04449 || mods[1].meets_methods_cfi_min || mods[1].table3.cfi!=="acceptable" || mods[1].table3.chi2_over_df!=="good" || !mods.every(m=>m.rmsea_displayed_endpoint_compatibility_whole_input) || f.map(a=>+a.intervals_overlap).join()!=="0,1,1")throw Error("source or check");
console.log(JSON.stringify({china_models:mods,uk_demographics_f_reference_checks:f},null,2));
