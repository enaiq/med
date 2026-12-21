import {readFileSync} from "node:fs";
function main(d) {
 const t=d.trial, o=t.overall, f=t.first_relapse, r=t.first_relapse_renal, p=d.domestic_trial, g=d.chinese_guideline_2022;
 const sum=(a)=>a.reduce((u,v)=>u+v,0);
 const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
 const p1=(k,n)=>Math.floor((2000*k+n)/(2*n))/10;
 const per=(a,b)=>a.map((k,i)=>p1(k,b[i]));
 const rr=(x)=>Number(x.toFixed(6));
 const gap=(a)=>rr(a[0]-a[1]);
 const checks={
   primary_counts_reproduce_2019: eq(per(o.vgpr_or_better_n,o.n),o.vgpr_or_better_pct),
   renal_orr_counts_reproduce: eq(per(r.orr_n,r.n),r.orr_pct),
   renal_vgpr_counts_reproduce: eq(per(r.vgpr_or_better_n,r.n),r.vgpr_or_better_pct),
   med_pfs_equals_primary: eq(p.printed_opt_median_pfs_months,o.median_pfs_months),
   med_vgpr_equals_primary: eq(p.printed_opt_vgpr_or_better_pct,o.vgpr_or_better_pct),
   media_equals_med: eq(d.chinese_media.pfs_months,p.printed_opt_median_pfs_months)&&eq(d.chinese_media.vgpr_pct,p.printed_opt_vgpr_or_better_pct),
   chinese_2025_orr_equals_first_relapse_renal_active_arm: d.chinese_consensus_2025.reported_ORR_pct_PVd===r.orr_pct[0],
   guideline_2022_correct_first_relapse: eq(g.first_relapse_orr_pct,f.orr_pct)&&eq(g.first_relapse_pfs_months,f.median_pfs_months),
   med_own_counts_match_own_vgpr: eq(per(p.own_vgpr_or_better_n,p.own_randomized),p.own_vgpr_or_better_pct)
 };
 if(!Object.values(checks).every(Boolean)) throw new Error("published correspondence failed");
 return {
   analysis_sets:{whole:sum(o.n),first_relapse:sum(f.n),first_relapse_renal:sum(r.n),independent_med_trial:sum(p.own_randomized)},
   whole:{pfs_months:o.median_pfs_months,pfs_gap_months:gap(o.median_pfs_months),vgpr_pct:per(o.vgpr_or_better_n,o.n)},
   first_relapse_renal:{pfs_months:r.median_pfs_months,pfs_gap_months:gap(r.median_pfs_months),orr_pct:per(r.orr_n,r.n),vgpr_pct:per(r.vgpr_or_better_n,r.n),pfs_ci_contains_one:r.pfs_ci[0]<=1&&r.pfs_ci[1]>=1},
   checks
 };
}
const d=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));console.log(JSON.stringify(main(d),null,2));
