#!/usr/bin/env node
"use strict";
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const {clinical:x,cao_nonclinical:v}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const fmt=(z,d=8)=>Number(z.toFixed(d)), zcrit=1.959963984540054;
const normalDouble=z=>{ const a=Math.abs(z),t=1/(1+.2316419*a);return 2*Math.exp(-a*a/2)/Math.sqrt(2*Math.PI)*t*(.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429)))); };
const contrast=(A,B)=>{
 const [a,b]=A,[c,d]=B;const OR=a*d/(b*c), log=Math.log(OR),se=Math.sqrt(1/a+1/b+1/c+1/d);
 return {OR,CI:[Math.exp(log-zcrit*se),Math.exp(log+zcrit*se)],P:normalDouble(log/se)};
};
const matches=(a,b)=>Math.abs(a-Number(b))<.0005;
const [Ln,Mn,Hn]=x.groups.map(g=>g.n), e=x.event_total, all=[];
for(let l=1;l<Ln;l++)for(let m=1;m<Mn;m++){
 const h=e-l-m;if(h<1||h>=Hn)continue;
 const arr=[[l,Ln-l],[m,Mn-m],[h,Hn-h]];
 all.push({event:[l,m,h],other:[Ln-l,Mn-m,Hn-h],moderate_low:contrast(arr[1],arr[0]),high_low:contrast(arr[2],arr[0])});
}
function pickOR(rows){return all.filter(a=>matches(a.moderate_low.OR,rows[0].OR)&&matches(a.high_low.OR,rows[1].OR));}
assert.equal(all.length,2060);
const a=pickOR(x.modelI.rows), b=pickOR(x.prose.rows);
assert.equal(a.length,1);assert.equal(b.length,0);
const a0=a[0];
const [l,m,h]=a0.event.map((v,i)=>[v,a0.other[i]]);
const cases=[
 {direction:"moderate_vs_low",source:"model I, same label",observed:x.modelI.rows[0],v:a0.moderate_low},
 {direction:"high_vs_low",source:"model I, same label",observed:x.modelI.rows[1],v:a0.high_low},
 {direction:"low_vs_high",source:"prose, labeled moderate vs low",observed:x.prose.rows[0],v:contrast(l,h)},
 {direction:"moderate_vs_high",source:"prose, labeled high vs low",observed:x.prose.rows[1],v:contrast(m,h)}
].map(q=>{
 const {direction,source,observed,v}=q;
 const matches3=[matches(v.OR,observed.OR),matches(v.CI[0],observed.CI[0]),matches(v.CI[1],observed.CI[1])];
 return {direction,source,observed,recomputed:{or:fmt(v.OR),CI:v.CI.map(o=>fmt(o)),ordinary_two_sided_wald_p:fmt(v.P)},matching_point_and_CI_endpoints_at_print_precision:matches3.filter(Boolean).length};
});
const results={
 inputs_scope:"Published counts and effect labels only; hypothetical complete simple unweighted model; candidate is not a patient record",
 clinical:{all_n:x.N,case_n:e,groups:x.groups,positive_cell_candidate_tables:all.length,model_I_unique_candidate_events:a0.event,model_I_unique_candidate_others:a0.other,prose_label_preserving_candidate_count:b.length,contrasts:cases,matching_points_and_CI_endpoints:cases.reduce((n,r)=>n+r.matching_point_and_CI_endpoints_at_print_precision,0),prose_last_or_differs_from_summary_0_1_on_matched_model:cases[3].recomputed.ordinary_two_sided_wald_p>Number(x.prose.includes_global_p_under)},
 independent_adaptation:{table2_record_role_sum:v.working_activity_record_count+v.reported_never_employed_count,table2_denominator:v.table2_total_denominator,table3_counts_sum:v.table3_counts.reduce((a,b)=>a+b,0),sum_if_prose_medium_low_used:v.table3_counts.reduce((a,b)=>a+b,0)-v.medium_low_table+v.medium_low_text,table3_medium_low_count:v.medium_low_table,summed_gender_medium_low:v.gender_medium_low.reduce((a,b)=>a+b,0),summed_age_medium_low:v.age_medium_low.reduce((a,b)=>a+b,0),published_percent:v.medium_low_percent_printed,table_medium_low_percent:fmt(100*v.medium_low_table/v.N),prose_medium_low_percent:fmt(100*v.medium_low_text/v.N)}
};
assert.equal(results.clinical.matching_points_and_CI_endpoints,12);
assert.equal(fmt(a0.moderate_low.P,3),Number(x.modelI.rows[0].P));assert.equal(fmt(a0.high_low.P,3),Number(x.modelI.rows[1].P));
assert.equal(results.independent_adaptation.table3_counts_sum,v.N);assert.equal(results.independent_adaptation.summed_gender_medium_low,v.medium_low_table);assert.equal(results.independent_adaptation.summed_age_medium_low,v.medium_low_table);
assert.equal(results.independent_adaptation.table2_record_role_sum,v.table2_total_denominator);
console.log(JSON.stringify(results,null,2));
