'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const v=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const p=v.table3_pearson,s=v.table1_total_sd;
const a=Math.abs(+p.BI_ZBI), b=Math.abs(+p.BI_CGQ), c=+p.CGQ_ZBI;
const h=.0005, ds=.005, n=v.n_complete_reported;
const r=x=>+x.toFixed(11);
const q=(a,b,c)=>(a*a+c*c-2*a*b*c)/(1-b*b);
const adjusted=x=>1-(1-x)*(n-1)/(n-3);
const fit=q(a,b,c);
assert(a-h>(b+h)*(c+h)&&c-h>(a+h)*(b+h));
const qLo=q(a-h,b+h,c-h),qHi=q(a+h,b-h,c+h);
const printed=v.table4.map(row=>{
 const R=+row.R,lo=(R-h)**2,hi=(R+h)**2,w=+row.R2;
 return {label:row.label,printed_R:R,printed_R_squared:w,
   square_at_printed_center:r(R*R),
   square_range_at_published_precision:[r(lo),r(hi)],
   intersects_printed_R_squared_rounding:Math.max(lo,w-h)<=Math.min(hi,w+h)};
});
const ratioYx=+s.ZBI/+s.BI;
const pointEst=(a,b,c)=>{
 const betaX=-(a-b*c)/(1-b*b);
 const betaM=(c-a*b)/(1-b*b);
 const t=-a*ratioYx, d=betaX*ratioYx, ind=-b*betaM*ratioYx;
 return {total:r(t),direct_adjusted_for_CGQ:r(d),indirect:r(ind),a_path_BI_to_CGQ:r(-b*(+s.CGQ/+s.BI)),indirect_share:r(ind/t)};
};
const aBound=[
 r(-(b+h)*(+s.CGQ+ds)/(+s.BI-ds)),
 r(-(b-h)*(+s.CGQ-ds)/(+s.BI+ds))
];
const ws=v.synthetic_rounding_witness;
const A=ws.absolute_BI_ZBI_corr,B=ws.absolute_BI_CGQ_corr;
const C=ws.indirect_share*(1-B*B)*A/B+A*B;
const syn=pointEst(A,B,C), synQ=q(A,B,C);
assert.equal((-A).toFixed(3),p.BI_ZBI);
assert.equal((-B).toFixed(3),p.BI_CGQ);
assert.equal(C.toFixed(3),p.CGQ_ZBI);
assert.equal((A*A).toFixed(3),v.table4[0].R2);
assert.equal((B*B).toFixed(3),v.table4[1].R2);
assert.equal(Math.sqrt(synQ).toFixed(3),v.table4[2].R);
assert.equal((C*C).toFixed(3),v.table4[2].R2);
assert.deepEqual([syn.total,syn.direct_adjusted_for_CGQ,syn.indirect].map(x=>x.toFixed(3)),v.table4.map(x=>x.coefficient));
assert.deepEqual(printed.map(k=>k.intersects_printed_R_squared_rounding),[true,true,false]);
assert(qLo>.6585&&adjusted(qLo)>.6585);
const result={
 table4_same_model_R_squaring:printed,
 conditional_common_sample_ordinary_OLS:{
  joint_R_squared:r(fit),joint_R:r(Math.sqrt(fit)),
  joint_R_squared_closed_3_correlations_rounding_range:[r(qLo),r(qHi)],
  adjusted_R_squared_two_predictors_n_312:r(adjusted(fit)),
  adjusted_R_squared_rounding_range:[r(adjusted(qLo)),r(adjusted(qHi))],
  single_predictor_CGQ_R_squared_at_printed_center:r(c*c)
 },
 different_path_roles:{point_estimates_from_aggregate_centers:pointEst(a,b,c), BI_to_CGQ_unadjusted_rounding_range:aBound,
   direct_pct_from_table4:r((+v.table4[1].coefficient/+v.table4[0].coefficient)*100),
   indirect_pct_from_table4:r((+v.table4[2].coefficient/+v.table4[0].coefficient)*100)},
 synthetic_rounding_witness:{
  description:"Only a compatible triple of correlations, with published total-score SDs as constants; no individual values and no claim about actual model input.",
  BI_ZBI:-A,BI_CGQ:-B,CGQ_ZBI:r(C),same_sample_joint_R:r(Math.sqrt(synQ)),same_sample_joint_R_squared:r(synQ),
  CGQ_only_R_squared:r(C*C),estimates:syn
 }
};
process.stdout.write(JSON.stringify(result,null,2)+'\n');
