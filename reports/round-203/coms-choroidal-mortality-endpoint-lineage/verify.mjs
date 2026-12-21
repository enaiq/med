import { readFileSync } from "node:fs";

function run(d) {
  const g=d.guide2015, c=d.consensus2021, r=d.coms18, m=d.coms26, f=d.coms28;
  const add = xs=>xs.reduce((a,b)=>a+b, 0);
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const reorder=(xs,from,to)=>to.map(k=>xs[from.indexOf(k)]);
  const expectedForGuide=reorder(r.five_year_survival_unadjusted,r.arm_order,g.arm_order);
  const deathForGuide=reorder(r.five_year_death_with_histopathology_confirmed_metastasis,r.arm_order,g.arm_order);
  const expectedFor2021=reorder(r.five_year_survival_unadjusted,r.arm_order,c.arm_order);
  const ck=(b,label)=>{if(!b) throw new Error(label);};
  ck(add(r.randomized)===1317 && add(r.all_deaths_at_report)===364,"mother counts");
  ck(same(g.five_year_OS_printed,r.five_year_survival_unadjusted),"initial row exact numeric pair");
  ck(same(g.metastasis_pair_printed,r.five_year_death_with_histopathology_confirmed_metastasis),"initial death pair exact digits");
  ck(!same(g.five_year_OS_printed,expectedForGuide) && !same(g.metastasis_pair_printed,deathForGuide),"arm order");
  ck(same(c.five_year_OS_printed,expectedFor2021),"2021 independent positive match");
  ck(m.combined_cohorts>add(r.randomized),"distinct longitudinal pool");
  const percentage=(k,n)=>(100*k/n).toFixed(2);
  return {
    COMS18_randomized_total:add(r.randomized),
    COMS18_all_deaths_by_cutoff_total:add(r.all_deaths_at_report),
    COMS18_all_deaths_by_cutoff_crude_percent_not_5y:r.all_deaths_at_report.map((k,i)=>percentage(k,r.randomized[i])),
    CN2015_order:g.arm_order,
    CN2015_printed_5y_OS_percent:g.five_year_OS_printed,
    primary_5y_OS_reordered_to_CN2015_percent:expectedForGuide,
    CN2015_printed_metastasis_pair_percent:g.metastasis_pair_printed,
    primary_5y_death_with_confirmed_metastasis_reordered_to_CN2015_percent:deathForGuide,
    CN2021_correct_OS_pair_percent:expectedFor2021,
    COMS26_combined_population:m.combined_cohorts,
    COMS26_actual_incidence_for_years_5_10_percent:m.actuarial_incidence,
    COMS28_12y_mortality_pair_in_plaque_enucleation_order:f.twelve_year_all_cause_mortality,
    COMS28_12y_death_with_confirmed_metastasis_pair:f.twelve_year_death_with_histopathology_confirmed_metastasis
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v), null, 2) + "\n");
