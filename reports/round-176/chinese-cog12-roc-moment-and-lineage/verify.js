"use strict";
const a=require("node:assert/strict"),fs=require("node:fs"),p=require("node:path");
const d=JSON.parse(fs.readFileSync(p.join(__dirname,"inputs.json"),"utf8"));
const b=d.xuzhou2020, n=b.groups.map(z=>z.n);
const sum=xs=>xs.reduce((t,v)=>t+v,0), rnd=(v,k=9)=>+v.toFixed(k);
function ratioHits(dec,ns){
 const v=BigInt(String(dec).replace(".",""));
 return ns.flatMap(n=>{
   const m=BigInt(n),out=[];
   for(let j=0n;j<=m;j++)if(2000n*j>=(2n*v-1n)*m&&2000n*j<=(2n*v+1n)*m)out.push({numerator:Number(j),denominator:n});
   return out;
 });
}
const through=m=>Array.from({length:m},(_,j)=>j+1);
const disp=["abstract","main"].map(key=>{
 const f=b[key].roc;
 const s=ratioHits(f.sensitivity_pct,[n[1]]), t=ratioHits(f.specificity_pct,[n[0]]);
 return {location:key,printed:f,sensitivity_at_29:s,specificity_at_31:t,
  sensitivity_at_most_29:ratioHits(f.sensitivity_pct,through(n[1])),
  specificity_at_most_31:ratioHits(f.specificity_pct,through(n[0])),
  first_sensitivity_denominator:ratioHits(f.sensitivity_pct,through(200))[0]?.denominator,
  first_specificity_denominator:ratioHits(f.specificity_pct,through(200))[0]?.denominator};
});
a.deepEqual(disp.map(z=>[z.sensitivity_at_29.length,z.specificity_at_31.length]),[[0,0],[0,0]]);
const intervals=(values)=>values.map(s=>{
 const r=0.5*10**-(s.split(".")[1]?.length||0),v=Number(s);return [rnd(v-r),rnd(v+r)];
});
const scoreFields=["means","sample_sds"].flatMap(k=>{
 const x=intervals(b.abstract[k]),y=intervals(b.main[k]);
 return b.groups.map(({key},i)=>({measure:k,group:key,abstract:b.abstract[k][i],body:b.main[k][i],abs_gap:rnd(Math.abs(b.abstract[k][i]-b.main[k][i]),4),overlap:Math.max(x[i][0],y[i][0])<=Math.min(x[i][1],y[i][1])}));
});
const auct=Object.keys(b.abstract.concurrent_by_test).map(key=>[key,b.abstract.concurrent_by_test[key],b.main.pearson_by_test[key]]);
const mm=intervals(b.main.means),ss=intervals(b.main.sample_sds);
const vs=n.map((v,j)=>(v-1)/v*ss[j][1]**2);
const cant=(gap,varCap)=>varCap/(varCap+gap**2);
function highPosAUC(pos,neg,integer=false){
 const gap=mm[pos][0]-mm[neg][1], vv=vs[pos]+vs[neg];
 a.ok(gap>0);
 return {gap,var_bound:vv,auc_min:1-(integer?(cant(gap,vv)+cant(gap+1,vv))/2:cant(gap,vv))};
}
function threshold(z,q,groupPositive){
 const g=groupPositive?mm[z][0]-q:q-mm[z][1];
 a.ok(g>0);
 const qmax=cant(g,vs[z]); const mx=Math.floor(n[z]*qmax+1e-12);
 return {n:n[z],distance:rnd(g),max_empirical_fraction:rnd(qmax),max_error_n:mx,min_success:rnd((n[z]-mx)/n[z])};
}
const loose=highPosAUC(1,0), stricter=highPosAUC(1,0,true), ad=highPosAUC(2,0);
const adverseMixed=(n[0]+n[2]*(1-highPosAUC(2,1).auc_min))/(n[0]+n[2]);
const bothCase=(n[1]*loose.auc_min+n[2]*ad.auc_min)/(n[1]+n[2]);
const rocBounds=[
  {positive:"MCI",negative:"control",auc_lower_continuous:rnd(loose.auc_min),auc_lower_integer_ties_half:rnd(stricter.auc_min),variance_max:rnd(loose.var_bound),mean_gap_min:rnd(loose.gap)},
  {positive:"MCI+AD",negative:"control",auc_lower_continuous:rnd(bothCase)},
  {positive:"MCI",negative:"control+AD",auc_upper_continuous:rnd(adverseMixed)}
];
const qs=[
  {rule:"integer_ge_6",MCI_false_negative:threshold(1,5,true),AD_false_negative:threshold(2,5,true),control_false_positive:threshold(0,6,false)},
  {rule:"score_le_6_can_be_negative",MCI_false_negative:threshold(1,6,true),AD_false_negative:threshold(2,6,true),control_false_positive:threshold(0,6,false)}
];
a.ok(rocBounds[0].auc_lower_continuous>.8855);
a.equal(qs[0].MCI_false_negative.max_error_n,4);
a.equal(qs[1].MCI_false_negative.max_error_n,5);
a.equal(qs[0].control_false_positive.max_error_n,3);
a.equal(scoreFields.filter(v=>!v.overlap).length,5);
function anova(x){
 const z=b[x],v=z.means.map(Number),s=z.sample_sds.map(Number),N=sum(n);
 const mu=sum(n.map((m,j)=>m*v[j]))/N;
 const ssb=sum(n.map((m,j)=>m*(v[j]-mu)**2));
 const ssw=sum(n.map((m,j)=>(m-1)*s[j]**2));
 const nu=N-3,F=(ssb/2)/(ssw/nu);
 return {location:x,df:[2,nu],F:rnd(F),p:+Math.exp((-nu/2)*Math.log1p(2*F/nu)).toPrecision(8)};
}
const controls=ratioHits(d.source2014.reported_specificity_pct,[d.source2014.group_counts.community_control]);
a.deepEqual(controls,[{numerator:301,denominator:365}]);
const out={published_total_n:[sum(Object.values(d.source2014.group_counts)),d.review.cog12_value],n_xuzhou:sum(n),score_fields:scoreFields,concurrent_correlation_printed_abstract_then_main:auct,
  threshold_nominal_grid:disp,threshold_moment_bounds:qs,empirical_auc_moment_bounds:rocBounds,
  internal_matching_checks:{body_and_discussion_same_rates:b.main.roc.sensitivity_pct===b.discussion.roc.sensitivity_pct&&b.main.roc.specificity_pct===b.discussion.roc.specificity_pct,
    ordinary_anova_both_versions:["abstract","main"].map(anova),source2014_example_empirical_specificity:controls},
  conditions:["Each diagnostic rate uses one equal-weight classification and nearest tenth of percentage displayed.",
  "Moment bounds assume Table 2 is mean and standard deviation from the same complete score samples; pass the more conservative rounding endpoints into the bound.",
  "AUC treats every case-control pair with equal weight, counting ties as 1/2; high scores are positive.", "No person-level data used."]};
process.stdout.write(JSON.stringify(out,null,2)+"\n");
