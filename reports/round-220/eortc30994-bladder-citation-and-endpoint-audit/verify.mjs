import fs from "node:fs";
import assert from "node:assert/strict";

function run(v){
 const m=v.publication.printedMeta, a=v.leowBladder, b=v.leowUpper, t=v.trial;
 const fields=(o)=>[o.k,o.n,o.hr,...o.ci,o.p];
 const matching=fields(m).map((x,i)=>x===fields(a)[i]);
 const denom=t.randomized.reduce((p,n)=>p+n,0);
 const deaths=t.deaths.reduce((p,n)=>p+n,0);
 const round=(x,d=6)=>Number(x.toFixed(d));
 const judge = ({ci,p,pUpper})=>({
  ci_includes_1:ci[0]<=1&&ci[1]>=1,
  p_label_below_point05:(p??pUpper)<0.05,
 });
 if(!matching.every(Boolean)||denom!==284||deaths!==148||
     v.publication.references["11"].id!==b.id||v.publication.references["11"].id===a.id||
     v.publication.printedTrial.id!==t.id||v.publication.printedTrial.refs.some(x=>v.publication.references[String(x)].id===t.doi)) {
    throw new Error("crosswalk invariant changed");
 }
 return {
  bibliography:{
   published_refs_11_12_13:[11,12,13].map(x=>v.publication.references[String(x)].id),
   numeric_945_cohort_source:a.id, source_point_fields_exact:matching.length,
   upper_tract_adjuvant_randomized_trials_in_actual_11:b.adjuvantRCT,
   upper_tract_os_studies_in_actual_11:b.kCisplatinOS,
   upper_tract_different_os_summary:[b.hr,b.ci,b.p],
   abc_refs_print_years:v.publication.printedTrial.refs.map(x=>v.publication.references[String(x)].year),
   abc_refs_reported_rcts_per_publication:v.publication.printedTrial.refs.map(x=>v.publication.references[String(x)].k),
   abc_refs_reported_n_per_publication:v.publication.printedTrial.refs.map(x=>v.publication.references[String(x)].n),
   target_randomized_trial:t.doi, target_first_online_year:Number(t.firstPublish.slice(0,4)),
  },
  analyzed_as_distinct:{
    pooled_bladder_OS:judge(a), single_trial_primary_OS:judge(t.os), single_trial_PFS:judge(t.pfs),
    sample:{planned:t.planned,randomized:denom,short_of_plan:t.planned-denom,
     enrollment_percent_of_plan:round(100*denom/t.planned), raw_deaths:deaths,
     raw_death_percent_by_arm:t.deaths.map((n,i)=>round(100*n/t.randomized[i]))},
    trial_PFS_five_year_percentage_point_difference:round(t.pfs.fiveYear[0]-t.pfs.fiveYear[1]),
  },
 };
}

const v=JSON.parse(fs.readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const out=JSON.stringify(run(v),null,2)+"\n";
if(process.argv.includes("--check")) assert.equal(out,fs.readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(out);
