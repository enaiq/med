"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const sum=xs=>xs.reduce((s,a)=>s+a,0);
const half=(x,h)=>[x-h,x+h];
const overlaps=(a,b)=>a[0]<=b[1]&&b[0]<=a[1];
function partition(o,interpretation) {
  const rows=o.rows;
  const n=sum(rows.map(r=>r[0]));
  const mean=sum(rows.map(([ni,m])=>ni*m))/n;
  const mHalf=o.tolerance_m;
  const dHalf=o.tolerance_dispersion;
  const scale=(d,ni)=>interpretation==="sample_SE"?d*Math.sqrt(ni):d;
  const within=(sign)=>sum(rows.map(([ni,_,s])=>(ni-1)*scale(s+sign*dHalf,ni)**2));
  const between=(sign)=>{
    let ss=0;
    for(let i=0;i<rows.length;i++) for(let j=0;j<i;j++) {
      const [ni,mi]=rows[i], [nj,mj]=rows[j];
      ss+=ni*nj/n*Math.max(0,Math.abs(mi-mj)+sign*2*mHalf)**2;
    }
    return ss;
  };
  const k=rows.length, dfWithin=n-k;
  const f=between(0)/(k-1)/(within(0)/dfWithin);
  const result={
    n,mean,mean_rounding_outer_envelope:half(mean,mHalf),
    total_sample_sd:Math.sqrt((within(0)+between(0))/(n-1)),
    sd_rounding_outer_envelope:[-1,1].map(z=>Math.sqrt((within(z)+between(z))/(n-1))),
    f,df_f:[k-1,dfWithin],
    f_rounding_outer_envelope:[between(-1)/(k-1)/(within(1)/dfWithin),between(1)/(k-1)/(within(-1)/dfWithin)]
  };
  if(k===2){
    const [[na,ma,da],[nb,mb,db]]=rows;
    const dist=Math.abs(ma-mb);
    const dP=(z)=>Math.sqrt(within(z)/dfWithin*(1/na+1/nb));
    const dW=(z)=>Math.sqrt(scale(da+z*dHalf,na)**2/na+scale(db+z*dHalf,nb)**2/nb);
    result.t_pooled_abs=dist/dP(0);
    result.t_welch_abs=dist/dW(0);
    result.t_pooled_rounding_outer_envelope=[Math.max(0,dist-2*mHalf)/dP(1),(dist+2*mHalf)/dP(-1)];
    result.t_welch_rounding_outer_envelope=[Math.max(0,dist-2*mHalf)/dW(1),(dist+2*mHalf)/dW(-1)];
    result.printed_abs_t_compatible={
      pooled:overlaps(result.t_pooled_rounding_outer_envelope,half(o.printed_t,.0005)),
      welch:overlaps(result.t_welch_rounding_outer_envelope,half(o.printed_t,.0005))
    };
  }
  const tar=x.fras_total.table3, h=x.fras_total.display_half_step;
  result.overlap_with_printed_table3={mean:overlaps(result.mean_rounding_outer_envelope,half(tar[0],h)),
                                    sample_sd:overlaps(result.sd_rounding_outer_envelope,half(tar[1],h))};
  result.overlap_with_printed_abstract_section_3_3={
    mean:overlaps(result.mean_rounding_outer_envelope,half(x.fras_total.abstract_section_3_3[0],h)),
    sample_sd:overlaps(result.sd_rounding_outer_envelope,half(x.fras_total.abstract_section_3_3[1],h))
  };
  return result;
}
const m=x.mediation;
function effects(o) {
  const h=m.tolerance_effect, a=Math.abs(o.indirect), t=Math.abs(o.total);
  const p=[100*(a-h)/(t+h),100*(a+h)/(t-h)];
  return {...o,direct_plus_indirect:o.direct+o.indirect,
    indirect_percent:100*a/t,indirect_percent_rounding_outer_envelope:p,
    printed_percent_compatible:overlaps(p,half(m.indirect_percent_printed,m.tolerance_percent))};
}
const groups=x.fras_partitions;
const out={
  cohort:{...x.cohort,recomputed_valid_percent:100*x.cohort.valid/x.cohort.distributed},
  patient_age:{results_count_sum:sum(x.patient_age.results_n),results_pct_sum:sum(x.patient_age.results_pct),
               table1_count_sum:sum(x.patient_age.table1_n),table1_pct_sum:sum(x.patient_age.table1_pct),
               oldest_count_delta:x.patient_age.table1_n[3]-x.patient_age.results_n[3],
               oldest_percentage_point_delta:x.patient_age.table1_pct[3]-x.patient_age.results_pct[3]},
  fras_total:{different_at_display_precision:{mean:!overlaps(half(x.fras_total.abstract_section_3_3[0],.005),half(x.fras_total.table3[0],.005)),
                                              sd:!overlaps(half(x.fras_total.abstract_section_3_3[1],.005),half(x.fras_total.table3[1],.005))}},
  partitions:{
    patient_sex_table1:{as_labeled_sample_sd:partition(groups.patient_sex_table1,"sample_SD"),alternative_sample_se:partition(groups.patient_sex_table1,"sample_SE")},
    caregiver_sex_table2:{as_labeled_sample_sd:partition(groups.caregiver_sex_table2,"sample_SD"),alternative_sample_se:partition(groups.caregiver_sex_table2,"sample_SE")},
    patient_adl_table1:partition(groups.patient_adl_table1,"sample_SD"),
    caregiver_other_assistance_table2:partition(groups.caregiver_other_assistance_table2,"sample_SD")
  },
  mediation:{printed_percent:m.indirect_percent_printed,section_3_5:effects(m.section_3_5),table4:effects(m.table4),
             text_minus_table_indirect_ci:[m.section_3_5.indirect_bc_95_ci[0]-m.table4.indirect_bc_95_ci[0],
                                           m.section_3_5.indirect_bc_95_ci[1]-m.table4.indirect_bc_95_ci[1]]},
  frasc_scale_range:[x.instrument.frasc_32_items.item_count*x.instrument.frasc_32_items.min_item_score,
                     x.instrument.frasc_32_items.item_count*x.instrument.frasc_32_items.max_item_score]
};
console.log(JSON.stringify(out,null,2));
