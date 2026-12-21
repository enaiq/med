// R276: official aggregates transcribed in sources.json, no patient rows.
const prose={n:168,mean:49.3,age_range:[16,77],male:42,female:56};
const table={n:168,female:105,mean:52.4,sd:14.4,
  imaging_groups:[{n:118,female:74,mean:53.1,sd:13.1},{n:50,female:31,mean:50.6,sd:17.1}]};
const tr={n:7,range:[37,59],median:52,male:6,female:1};
const bf={n:10,clinical_laterality:[9,1],follow_up_n:9,outcome_counts:[5,3,1]};
const add=a=>a.reduce((s,x)=>s+x,0);
const q=x=>Number(x.toFixed(10));
const pG=table.imaging_groups;
const n=add(pG.map(v=>v.n));
const m=add(pG.map(v=>v.n*v.mean))/n;
const groupMeanRoom=.05;
const pool=Math.sqrt(add(pG.map(v=>(v.n-1)*v.sd**2+v.n*(v.mean-m)**2))/(n-1));
const result={
  prose:{...prose,printed_sex_sum:prose.male+prose.female,printed_sex_sum_minus_total:prose.male+prose.female-prose.n,
    mean_display_interval:[q(prose.mean-.05),q(prose.mean+.05)]},
  table_1:{...table,sex_breakdown:{female_group_sum:add(pG.map(v=>v.female)),female_fraction:table.female/n,female_minus_prose:table.female-prose.female},
    n_sum:n,weighted_mean:q(m),weighted_mean_1dp:m.toFixed(1),
    weighted_mean_interval_from_subgroup_display:[q(m-groupMeanRoom),q(m+groupMeanRoom)],
    table_total_mean_display_interval:[q(table.mean-.05),q(table.mean+.05)],
    age_interval_min_gap_to_prose:q(m-groupMeanRoom-(prose.mean+.05)),illustrative_pooled_sample_sd_at_printed_values:q(pool)},
  tongren_clinical:{...tr,sex_counts_sum:tr.male+tr.female},
  friendship_clinical:{...bf,laterality_sum:add(bf.clinical_laterality),follow_up_outcome_sum:add(bf.outcome_counts)}
};
if(n!==table.n||!((m-groupMeanRoom)>prose.mean+.05)||result.table_1.sex_breakdown.female_group_sum!==105||result.friendship_clinical.follow_up_outcome_sum!==9)throw new Error("aggregate check failed");
console.log(JSON.stringify(result,null,2));
