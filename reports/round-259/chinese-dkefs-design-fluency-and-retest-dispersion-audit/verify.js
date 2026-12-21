"use strict";
// Offline reproduction. Only published group summaries, no individual records.
const fs=require("node:fs"), path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const C=I.ntu_chang, T=I.ntunhs_lu, R=x=>+x.toFixed(9);
const ceilDiv=(a,b)=>(a+b-1n)/b;
function moments(n,m,d){
  const N=BigInt(n), M=BigInt(m), D=BigInt(d), w=200n, w2=w*w;
  const low=ceilDiv(N*(2n*M-1n),w), high=N*(2n*M+1n)/w;
  let summaries=0, necessaryPairs=0;
  for(let s=low;s<=high;++s){
    ++summaries;
    const a=(2n*D-1n)**2n*N*(N-1n), b=(2n*D+1n)**2n*N*(N-1n);
    let qlo=ceilDiv(a+s*s*w2,N*w2);
    const qhi=(b+s*s*w2)/(N*w2);
    if(qlo%2n!==s%2n)++qlo;
    if(qlo<=qhi)necessaryPairs+=Number((qhi-qlo)/2n+1n);
  }
  return {n,mean_only_sums:summaries,necessary_mean_sd_parity_moment_pairs:necessaryPairs};
}
const t1=C.table1_raw_design_fluency_switching;
const mr=t1.rows.map(([group,n,m,d])=>{
  const hits=Array.from({length:n-1},(_,i)=>moments(i+2,m,d));
  return {group,headers_and_full_count_check:hits.at(-1),
     n_satisfying_mean: hits.filter(x=>x.mean_only_sums).map(x=>x.n),
     n_passing_necessary_joint_conditions:hits.filter(x=>x.necessary_mean_sd_parity_moment_pairs).map(x=>x.n)};
});
const K=T.multiplier_for_MDC*Math.SQRT2,W=T.half_width_display;
const methods={first:(a,b)=>a, second:(a,b)=>b, sd_arithmetic_mean:(a,b)=>(a+b)/2, sd_root_mean_square:(a,b)=>Math.hypot(a,b)/Math.SQRT2};
const R27=T.table_values.rows_by_table.flatMap(([table,rows])=>rows.map(([a,b,i,sem,mdc],idx)=>{
  const l=Math.max(sem-W.sem,(mdc-W.mdc)/K), h=Math.min(sem+W.sem,(mdc+W.mdc)/K);
  const options=Object.fromEntries(Object.entries(methods).map(([name,f])=>{
    const x=f(a-W.sd,b-W.sd)*Math.sqrt(1-(i+W.icc));
    const y=f(a+W.sd,b+W.sd)*Math.sqrt(1-(i-W.icc));
    return [name,{SEM_range:[R(x),R(y)],joint_compatible:l<=h&&x<=h&&y>=l}];
  }));
  return {table,row:idx+1,sem_mdc_joint_interval:[R(l),R(h)],sem_mdc_directly_compatible:l<=h,...options};
}));
const out={
  chang_design_fluency:{
    published_sample_structure:{full:C.full_n,selected_table_headers:t1.rows.reduce((q,x)=>q+x[1],0),explicit_healthy_outside_main:C.healthy_subgroup_outside_main_comparisons_n,selected_mci:t1.rows[1][1]+t1.rows[2][1]},
    published_raw_score_adjusted_p_is_not_used_in_lattice:t1.printed_p,
    rows:mr, joint_necessary_total_n_upper_by_table_headers:mr.reduce((q,row)=>q+Math.max(...row.n_passing_necessary_joint_conditions),0)
  },
  thesis_separate_adult_comparison:{
    n:T.n,rows:R27.length,sem_mdc_identity_alone_compatible:R27.filter(x=>x.sem_mdc_directly_compatible).length,
    joint_rounding_compatibility:Object.fromEntries(Object.keys(methods).map(k=>[k,R27.filter(x=>x[k].joint_compatible).length])),rows_detail:R27
  }
};
console.log(JSON.stringify(out,null,2));
