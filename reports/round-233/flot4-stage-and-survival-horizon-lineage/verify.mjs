import {readFileSync} from 'node:fs';
const z=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const d=z.domestic,p=z.primary,r=z.reg,a=z.asco2017,b=z.annals2017;
const sum=xs=>xs.reduce((s,x)=>s+x,0);
const assert=(test,key)=>{if(!test)throw Error(key);};
const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
const round=(x,k=6)=>Number(x.toFixed(k));
const erfc=x=>{const t=1/(1+.3275911*x);return ((.254829592+t*(-.284496736+t*(1.421413741+t*(-1.453152027+t*1.061405429))))*t*Math.exp(-x*x));};
const neg=sum(r.clinical_node_negative), total=sum(r.enrolled);
assert(equal(d.table_randomized,p.randomized)&&equal(p.randomized,r.enrolled)&&p.total_randomized===total,'ITT totals');
assert(r.enrolled.every((n,i)=>n===r.clinical_node_negative[i]+r.clinical_node_positive[i]),'All cN counts reconcile');
assert(neg>0&&d.table2_stage.includes('N+')&&d.prose_stage.includes(' OR '),'Node labels');
assert(equal(d.os_months,p.median_os_months)&&equal(d.os_months,r.median_os_months)&&d.prose_os_p===r.os_p,'Median OS fingerprint');
assert(equal(d.duration_months,a.median_pfs_months)&&equal(d.duration_months,b.reported_progression_free_months)&&a.reported_p===d.prose_duration_p,'Duration fingerprint in different releases');
assert(a.reported_p!==b.reported_p,'Publication-specific P values');
const percentages=r.r0_counts.map((n,i)=>100*n/r.enrolled[i]); 
assert(equal(percentages.map(x=>Math.round(x)),d.table_r0_integer_percent),'R0 percentage control');
const [r0,r1]=r.r0_counts, s0=r.enrolled[0]-r0, s1=r.enrolled[1]-r1;
const chi=(r0*s1-r1*s0)**2*total/(r.enrolled[0]*r.enrolled[1]*(r0+r1)*(s0+s1));
const pv=erfc(Math.sqrt(chi/2));
assert(round(pv,3)===d.prose_r0_p&&round(pv,4)===r.r0_print_p,'R0 ordinary Pearson control');
console.log(JSON.stringify({
 status:'PASS',arms:z.arm_order,randomized_total:total,
 clinical_node_negative:{
  counts:r.clinical_node_negative,total:neg,percent_total:round(100*neg/total),
  arm_percentages:r.clinical_node_negative.map((n,i)=>round(100*n/r.enrolled[i])),
  clinical_t1_total_same_baseline_other_marginal:sum(r.clinical_t1)
 },
 time_summaries:{
  median_os_months:p.median_os_months,os_median_difference_months:p.median_os_months[1]-p.median_os_months[0],
  five_year_os_percent:r.five_year_os_percent,
  five_year_os_point_difference:r.five_year_os_percent[1]-r.five_year_os_percent[0],
  asco_median_pfs_months:a.median_pfs_months,asco_p:a.reported_p,annals_p:b.reported_p
 },
 r0_positive_control:{counts:r.r0_counts,r0_percentages:percentages.map(x=>round(x)),chisq:round(chi),standard_pearson_p_approx:round(pv,8)}
},null,2));
