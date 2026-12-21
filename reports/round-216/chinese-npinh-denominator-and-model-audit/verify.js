"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")),a=x.lu2022,c=x.chen2018Abstract;
const n=a.groups[0].n,m=a.groups[1].n;
const total=xs=>xs.reduce((p,q)=>p+q,0);
const matches=(k,d,q,decimals=1)=>{const f=2n*100n*10n**BigInt(decimals)*BigInt(k);return BigInt(2*q-1)*BigInt(d)<=f&&f<BigInt(2*q+1)*BigInt(d);};
const counts=(d,q,decimals=1)=>Array.from({length:d+1},(_,i)=>i).filter(k=>matches(k,d,q,decimals));
const oneTo=(z,f)=>Array.from({length:z},(_,i)=>i+1).filter(d=>f(d));
const pctRows=a.nursingHomeClinicallySignificantPrintedPctTenths.map(q=>({printed_pct:q/10,exact_n:m,counts:counts(m,q),effective_denominators_through_n:oneTo(m,d=>counts(d,q).length)}));
const diag=a.groups.map(g=>({group:g.id,n:g.n,reported_diagnosis_count_sum:total(g.diagnosis),excess:total(g.diagnosis)-g.n,all_cells_match_n_percent:g.diagnosis.every((v,i)=>matches(v,g.n,g.diagnosisPctTenths[i])),cdr_count_sum:total(g.cdr)}));
const first25_1=oneTo(167,d=>counts(d,251).length)[0];
const firstControl=(p,q)=>{const e=n-p,f=m-q;return (n+m)*(p*f-e*q)**2/(n*m*(p+q)*(e+f));};
const controls=a.threePearsonPositiveControls.map(z=>({id:z.id,printed:z.printed_chi2,recomputed:firstControl(...z.c)}));
const anyNursingCount=counts(c.n_residents,c.any_symptoms_pct_tenths);
const apathyOld=counts(c.n_residents,c.apathy_percent_integer,0);
const cdrSame=a.groups[1].cdr.every((k,i)=>matches(k,m,c.cdr_pct_tenths[i]));
function twonorm(z){
  const M=4096,h=10/M,f=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
  let s=f(z)+f(z+10);
  for(let i=1;i<M;i++)s+=(i%2?4:2)*f(z+i*h);
  return 2*h*s/3;
}
const z95=1.959963984540054;
const z=(o,l,u)=>2*z95*Math.log(o)/Math.log(u/l);
const wald=a.modelWaldRows.map(row=>{
 const o=row.odds_ratio,l=row.ci_lower,u=row.ci_upper,g=.005;
 const min=twonorm(z(o+g,l+g,u-g)),max=twonorm(z(o-g,l-g,u+g));
 return{id:row.id,printed_p_upper:row.printed_p_upper,p_from_displayed:twonorm(z(o,l,u)),p_min_all_independent_input_rounding:min,p_max_all_independent_input_rounding:max,conditional_cutoff_compatible:min<row.printed_p_upper};
});
const nestedDesign=a.designCells.map(z=>[+(z.careSetting==="community"),+(z.informant==="family"),+(z.inventory==="NPI")]);
if(diag.map(z=>z.excess).join()!=="0,1" || !diag.every(d=>d.all_cells_match_n_percent) || pctRows.map(r=>r.counts.join()).join()!==",,27,44" || pctRows[0].effective_denominators_through_n.length!==0 || first25_1!==167 || !controls.every(z=>Number(z.recomputed.toFixed(2))===z.printed) || !cdrSame || anyNursingCount[0]!==104 || apathyOld[0]!==64 || wald.map(w=>+w.conditional_cutoff_compatible).join()!=="0,0,0,1" || nestedDesign.map(x=>x.join()).join(";")!=="1,1,1;0,0,0")throw Error("Source transcriptions, condition or positive control changed");
console.log(JSON.stringify({
 diagnosis_partition:diag,
 printed_nursing_home_clinically_significant_proportion_grids:pctRows,
 first_denominator_compatible_with_25_1_pct:first25_1,
 first_denominator_example_count:counts(first25_1,251),
 conditional_simple_Pearson_positive_controls:controls,
 validated_link_across_article_aggregate_comparison:{number_of_residents:[c.n_residents,m],all_nursing_home_CDR_proportions_match:cdrSame,any_symptom_2018_candidate_counts:anyNursingCount,any_symptom_2022_printed_count:a.anyBPSD[1],apathy_2018_compatible_count_at_n112:apathyOld,apathy_2022_prevalence_printed_count:a.apathy_nursing_home_prevalence.printed_count,apathy_2022_clinically_significant_compatible_counts:counts(m,a.apathy_nursing_home_clinical_significance_pct_tenths)},
 conditional_log_wald:wald,
 source_definition_design_indicators:{rows:nestedDesign,indicator_columns:"community, family, NPI (versus NPI-NH)",rank_without_intercept:1,rank_with_intercept:2}
},null,2));
