"use strict";
function check(e){
 const {journal_review:r,original_abstract:a,domestic_consensus:c}=e.sources;
 const R=(x,d)=>Math.round(1000*x/d)/10;
 const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
 const sums=[0,1].map(i=>[r.strata.reduce((x,z)=>x+z.events[i],0),r.strata.reduce((x,z)=>x+z.n[i],0)]);
 const point=100*r.strata[0].events[0]/r.strata[0].n[0];
 const review_pct=R(r.overall_events[1],r.primary_analysis_n[1]);
 const author_pct=R(a.overall_events[1],a.primary_analysis_n[1]);
 if(r.reference.matched_doi!==a.doi || c.reference_doi!==a.doi ||
    !same(r.first_stratum_study,a.first_stratum_study) ||
    R(r.strata[0].events[0],r.strata[0].n[0])!==a.first_stratum_study.percent ||
    point>=a.first_stratum_study.printed_ci95[0] ||
    c.point_pct!==a.first_stratum_study.percent ||
    c.printed_ci95[0]===a.first_stratum_study.printed_ci95[0] ||
    review_pct===r.overall_printed_percent[1] || author_pct!==a.overall_printed_percent[1] ||
    !sums.every(([num,den],i)=>num===a.overall_events[i]&&den===a.primary_analysis_n[i])) {
   throw new Error("区间或组级分母对位失败");
 }
 return {subgroup_point_pct:Number(point.toFixed(4)), printed_ci_first_and_review:a.first_stratum_study.printed_ci95,
         distinct_consensus_ci:c.printed_ci95, control_review_fraction:[r.overall_events[1],r.primary_analysis_n[1],review_pct],
         control_author_fraction:[a.overall_events[1],a.primary_analysis_n[1],author_pct], two_subgroup_sums:sums};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module){
 const fs=require("node:fs"), path=require("node:path");
 console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
