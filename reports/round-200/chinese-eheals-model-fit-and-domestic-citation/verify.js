"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const gap=(v,h)=>[v-h,v+h];
const intersection=(...rr)=>[Math.max(...rr.map(a=>a[0])),Math.min(...rr.map(a=>a[1]))];
const overlap=(...rr)=>{const [lo,hi]=intersection(...rr); return lo<=hi;};
const {xu,ma}=x;
const n=xu.psychometric_n;
const baseDF=xu.observed_scale_count*(xu.observed_scale_count-1)/2;
const out={
 xu_urban:{
   published_text_pct:xu.urban.prose_pct,
   text_count_over_text_denominator_pct:100*xu.urban.prose_count/xu.urban.prose_denominator,
   published_table_pct:xu.urban.table_pct,
   table_registered_count:xu.urban.table_count+xu.urban.table_other,
   table_count_over_known_table_category_total_pct:100*xu.urban.table_count/(xu.urban.table_count+xu.urban.table_other),
   table_count_over_total_study_n_pct:100*xu.urban.table_count/n
 },
 planned_rmsea_threshold:xu.comparisons.paper_fair_rmsea_max,
 independence_base_df:baseDF,models:[]
};
for(const m of xu.models){
 const [dLo,dHi]=gap(m.chi2-m.df,m.chi2_half);
 const coefHalf=.005;
 const [cLo,cHi]=gap(m.cfi,coefHalf), [tLo,tHi]=gap(m.tli,coefHalf);
 const base_cfi=[dLo/(1-cLo),dHi/(1-cHi)];
 const base_tli=[baseDF*dLo/m.df/(1-tLo),baseDF*dHi/m.df/(1-tHi)];
 const rmsea=q=>Math.sqrt(Math.max(0,q)/(m.df*(n-1)));
 const rm=rmsea(m.chi2-m.df);
 const rounded_rmsea_range=[rmsea(dLo),rmsea(dHi)];
 const tli_from_cfi=gap(m.cfi,coefHalf).map(c=>1-baseDF/m.df*(1-c));
 const p=(m.bic-m.aic)/(Math.log(n)-2);
 const k=Math.round(p);
 out.models.push({
  name:m.name,
  ordinary_RMSEA:rm, RMSEA_from_chi2_display_envelope:rounded_rmsea_range,
  ordinary_RMSEA_rounds_to_printed:Number(rm.toFixed(2))===m.rmsea,
  ordinary_baseline_discrepancy_from_CFI:base_cfi,
  ordinary_baseline_discrepancy_from_TLI:base_tli,
  intersection_using_CFI_and_TLI:intersection(base_cfi,base_tli),
  ordinary_TLI_from_reported_CFI_envelope:tli_from_cfi,
  TLI_table_compatible_with_CFI_conditional:overlap(tli_from_cfi,gap(m.tli,coefHalf)),
  estimated_params_from_BIC_minus_AIC:p,nearest_parameter_count:k,
  BIC_minus_AIC_holding_parameter_count:k*(Math.log(n)-2)
 });
}
const [a,b,c,d]=out.models;
out.ordinary_CFI_baseline_comparison={
  intersection_one_and_revised_one:intersection(a.ordinary_baseline_discrepancy_from_CFI,b.ordinary_baseline_discrepancy_from_CFI),
  elementary_ordinary_CFI_common_baseline_possible:overlap(a.ordinary_baseline_discrepancy_from_CFI,b.ordinary_baseline_discrepancy_from_CFI),
  gap_one_and_revised_one:a.ordinary_baseline_discrepancy_from_CFI[0]-b.ordinary_baseline_discrepancy_from_CFI[1]
};
out.revised_two_factor_prose_TLI_compatible_with_CFI=overlap(d.ordinary_TLI_from_reported_CFI_envelope,gap(xu.comparisons.prose_revised_two_tli,.005));
out.exercise_likelihood_control=xu.models.slice(1).map((m,i)=>{
 const first=xu.models[0], dp=out.models[i+1].nearest_parameter_count-out.models[0].nearest_parameter_count;
 return {comparison:m.name+" minus one_factor", delta_params:dp,
   printed_AIC_difference:m.aic-first.aic,
   ordinary_AIC_difference:m.chi2-first.chi2+2*dp,
   printed_BIC_difference:m.bic-first.bic,
   ordinary_BIC_difference:m.chi2-first.chi2+Math.log(n)*dp};
});
const share=(point,total)=>{
 const u=Math.abs(point),v=Math.abs(total),e=ma.effect_half;
 return {center:100*u/v,envelope:[100*(u-e)/(v+e),100*(u+e)/(v-e)]};
};
const ds=share(ma.direct,ma.total),is=share(ma.indirect,ma.total);
const iFromPct=[
 (ma.indirect_pct-ma.pct_half)/100*(Math.abs(ma.total)-ma.effect_half),
 (ma.indirect_pct+ma.pct_half)/100*(Math.abs(ma.total)+ma.effect_half)
];
const sumRange=gap(ma.direct+ma.indirect,2*ma.effect_half);
out.ma={
 valid_response_pct:100*ma.valid/ma.invited,
 printed_indirect_pct:ma.indirect_pct,printed_direct_pct:ma.direct_pct,
 direct_share_from_printed_coefficients:ds,indirect_share_from_printed_coefficients:is,
 direct_share_compatible:overlap(ds.envelope,gap(ma.direct_pct,ma.pct_half)),
 indirect_share_compatible:overlap(is.envelope,gap(ma.indirect_pct,ma.pct_half)),
 indirect_abs_required_by_printed_share_and_total:iFromPct,
 printed_indirect_abs_range:gap(Math.abs(ma.indirect),ma.effect_half),
 one_minus_direct_share_point_pct:100-ds.center,
 point_total_minus_direct:ma.total-ma.direct,
 exact_additivity_is_rounding_compatible:overlap(sumRange,gap(ma.total,ma.effect_half))
};
console.log(JSON.stringify(out,null,2));
