import {readFileSync} from 'node:fs';
const v=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const p=v.primary,ca=v.ca,r=v.protocol,e=v.eortc,s=v.esmo_reporter,j=v.chinese_2025;
const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
const sum=x=>x.reduce((a,b)=>a+b,0);
function assert(bool,key){if(!bool)throw Error(key);}
assert(p.randomized===sum(p.randomized_arms)&&p.randomized===sum(ca.randomized_arms)&&eq(p.randomized_arms,ca.randomized_arms),'Whole randomized population');
assert(e.randomized===p.randomized&&e.sites===p.n_sites,'Participant and site positive control');
assert(r.minimum_age.value===18&&r.minimum_age.inclusive,'Adults');
assert(r.explicit_T1N1_eligible&&r.explicit_T2N0_ineligible&&!ca.table_t_levels.includes(r.pair_example.T),'Stage counterexample uses eligibility only');
assert(r.allowed_site_labels.includes('gastroesophageal_junction')&&v.pku.location_label!=='gastroesophageal_junction','Anatomic scope');
assert(p.os_95ci[0]<1&&1<p.os_95ci[1],'Published OS interval');
assert(eq(s.median_os_months.map(Math.round),p.median_os_months_rounded)&&eq(s.median_pfs_months.map(Math.round),p.median_pfs_months_rounded),'Same results at separate reporting precision');
assert(eq([...s.median_os_months].reverse(),j.listed_in_numeric_order_median_os_months)&&eq([...s.median_pfs_months].reverse(),j.listed_in_numeric_order_median_pfs_months),'Chinese figures, control then CRT (same numbers)');
console.log(JSON.stringify({
 status:'PASS',randomized_whole:sum(p.randomized_arms),sites:p.n_sites,countries:e.countries,
 stage_witness:{label:'cT1N1 (Stage IB protocol example)',eligible_under_published_protocol:true,represented_by_T3_to_T4_table_label:false,proves_actual_stratum_count:false},
 anatomic:{reported_by_eortc_gej_share:e.grouped_GEJ_share_words,exact_gej_count_in_this_verification:null},
 controls:{esmo_median_os_CT_then_CRT:[...s.median_os_months].reverse(),esmo_median_pfs_CT_then_CRT:[...s.median_pfs_months].reverse(),published_os_95ci:p.os_95ci}
},null,2));
