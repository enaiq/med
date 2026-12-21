const pct=(k,n,d=2)=>Number((100*k/n).toFixed(d));
const fixed=(x,d=9)=>Number(x.toFixed(d));
const mean=(counts,part)=>counts.reduce((s,a,i)=>s+a*part[i],0)/counts.reduce((s,a)=>s+a,0);
const ordinaryRoundedMeanRange=(m)=>[m-.005,m+.005];
const pack=(n,values)=>{const m=mean(n,values);return {n,values,weighted:fixed(m),rounding_window:ordinaryRoundedMeanRange(m).map(x=>fixed(x))};};
const phenotype=pack([35,19],[14.51,12.47]), onset=pack([8,46],[24.25,11.98]);
const printedWindow=ordinaryRoundedMeanRange(13.85).map(x=>fixed(x));
const a=[13,11,2], complex=[4,3,1], printed=[21.06,15.79,5.26], total=[24.07,20.37,3.70];
const out={
 cohort:{initial_diagnostic_frame:95, clinical_hsp:54, initial_consultation_age_range:[20,72], adult_onset:46, earlier_onset:8},
 gait:{
   adult_onset_printed_n:a,
   adult_onset_printed_percent:printed,
   adult_onset_calc_percent:a.map(k=>pct(k,46)),
   complex_printed_n:complex,
   complex_printed_percent:[21.06,15.79,5.26],
   complex_calc_percent:complex.map(k=>pct(k,19)),
   three_printed_percentages_identical:true,
   total_publish:total,
   total_calc_54:a.map(k=>pct(k,54)),
   status_balance_54:41+11+2
 },
 duration_years:{
   total_printed:13.85, total_rounding_window:printedWindow,
   from_clinical_phenotypes:phenotype, from_onset_strata:onset,
   overlapping_subgroup_window:[Math.max(phenotype.rounding_window[0],onset.rounding_window[0]),Math.min(phenotype.rounding_window[1],onset.rounding_window[1])],
   minimal_gaps_to_total:[phenotype,onset].map(v=>fixed(printedWindow[0]-v.rounding_window[1])),
   diagnostic_delay_positive_control:pack([8,46],[24.38,10.54])
 }
};
out.gait.three_printed_percentages_identical=(out.gait.adult_onset_printed_percent.join()===out.gait.complex_printed_percent.join());
if(!out.gait.three_printed_percentages_identical || out.gait.total_calc_54.join()!==total.join()
   || out.gait.status_balance_54!==54 || !out.duration_years.minimal_gaps_to_total.every(x=>x>0)
   || Number(out.duration_years.diagnostic_delay_positive_control.weighted.toFixed(2))!==12.59) throw new Error("Publication-field check failed");
console.log(JSON.stringify(out,null,2));
