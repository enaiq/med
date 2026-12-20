'use strict';
const fs = require('node:fs');
const path = require('node:path');
const A = require('node:assert/strict');
const x = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const a = x.zhou_cn_2024, z = 1.959963984540054;
const h = .5 * 10 ** (-a.table3_decimals);
const range = v => [v - h, v + h];
const overlap = (u, v) => Math.max(u[0], v[0]) <= Math.min(u[1], v[1]);
function jointlyCompatible(r) {
  const [bl,bh] = range(r.b), [sl,sh] = range(r.se);
  let polygon = [[bl,sl],[bh,sl],[bh,sh],[bl,sh]];
  function clip(u,v,q) {
    const dst = point => u*point[0]+v*point[1]-q;
    const out = [];
    for(let i=0;i<polygon.length;i++){
      const p=polygon[i],s=polygon[(i+1)%polygon.length], f=dst(p), g=dst(s);
      if(f<=0)out.push(p);
      if((f<0&&g>0)||(f>0&&g<0)){const t=f/(f-g);out.push([p[0]+t*(s[0]-p[0]),p[1]+t*(s[1]-p[1])]);}
    }
    polygon=out;
  }
  function logBounds(mark,coef){
    const [l,u]=range(mark).map(Math.log);
    clip(1,coef,u);
    clip(-1,-coef,-l);
  }
  logBounds(r.or, 0);
  logBounds(r.ci[0], -z);
  logBounds(r.ci[1], z);
  const sg=Math.sign(r.b);
  clip(sg,-Math.sqrt(r.wald_chi2+h),0);
  clip(-sg,Math.sqrt(r.wald_chi2-h),0);
  return polygon.length>0;
}
function wald(r){
  const [lBh,uBh]=range(r.b), [ls,us]=range(r.se);
  const expBounds=[Math.exp(lBh), Math.exp(uBh)], orBounds=range(r.or);
  const lRange=range(r.ci[0]), uRange=range(r.ci[1]);
  const center=[Math.sqrt(lRange[0]*uRange[0]),Math.sqrt(lRange[1]*uRange[1])];
  return {
      row:r.row,
      printed_or_outside_reported_ci_even_with_rounding:orBounds[1]<lRange[0]||orBounds[0]>uRange[1],
      from_printed_beta:Math.exp(r.b),
      allowable_exp_beta:expBounds,
      printed_or_matches_exp_beta_to_rounding:overlap(expBounds,orBounds),
      allowable_normal_wald_lower:[Math.exp(lBh-z*us),Math.exp(uBh-z*ls)],
      allowable_normal_wald_upper:[Math.exp(lBh+z*ls),Math.exp(uBh+z*us)],
      geometric_center_under_log_symmetry:center,
      reported_or_matches_center_to_rounding:overlap(center,orBounds),
      simultaneous_same_rounded_beta_se_or_ci_and_wald_chi_square:jointlyCompatible(r)
  };
}
const rows=a.table3.map(wald);
const xh=.5*10**(-a.pac_groups.rounding_precision);
function candidateMoment(row){
  const out=[];
  for(let s=Math.ceil(row.n*(row.mean-xh));s<=Math.floor(row.n*(row.mean+xh));s++){
    const qmin=s*s/row.n+(row.n-1)*(row.sd-xh)**2;
    const qmax=s*s/row.n+(row.n-1)*(row.sd+xh)**2;
    const qs=[];
    for(let q=Math.ceil(qmin);q<=Math.floor(qmax);q++)if(q%2===s%2)qs.push(q);
    if(qs.length>0)out.push({s,qs});
  }
  return out;
}
const g1=a.pac_groups.high_social_support,g2=a.pac_groups.low_social_support,g=a.pac_groups.all;
const [c1,c2,c]=[g1,g2,g].map(candidateMoment);
A.equal(c1.length,1);A.equal(c2.length,1);A.equal(c.length,1);
let npairs=0,closePooled=0,closeWelch=0;
const pt=[],wt=[], printedAbs=Math.abs(a.pac_groups.printed_t_low_minus_high);
A.equal(c1[0].s+c2[0].s,c[0].s);
for(const q1 of c1[0].qs)for(const q2 of c2[0].qs){
  if(!c[0].qs.includes(q1+q2))continue;
  npairs++;
  const v1=(q1-c1[0].s**2/g1.n)/(g1.n-1),v2=(q2-c2[0].s**2/g2.n)/(g2.n-1);
  const delta=c1[0].s/g1.n-c2[0].s/g2.n;
  const p=Math.abs(delta/Math.sqrt((((g1.n-1)*v1+(g2.n-1)*v2)/(g.n-2))*(1/g1.n+1/g2.n)));
  const w=Math.abs(delta/Math.sqrt(v1/g1.n+v2/g2.n));
  pt.push(p); wt.push(w);
  if(Math.abs(p-printedAbs)<=xh)closePooled++;
  if(Math.abs(w-printedAbs)<=xh)closeWelch++;
}
const j=x.versions.lou_version_application_jmir_2025;
const groupCheck={
  only_compatible_total_sums:[c1[0].s,c2[0].s,c[0].s],
  pair_count_in_necessary_aggregate_moment_set:npairs,
  equal_variance_abs_t_range:[Math.min(...pt),Math.max(...pt)],
  equal_variance_t_pair_count_agree_at_printed_precision:closePooled,
  unequal_variance_abs_t_range:[Math.min(...wt),Math.max(...wt)],
  unequal_variance_t_pair_count_agree_at_printed_precision:closeWelch
};
A.deepEqual(rows.map(r=>r.simultaneous_same_rounded_beta_se_or_ci_and_wald_chi_square),[false,false,false,true,true]);
A.equal(rows[1].printed_or_outside_reported_ci_even_with_rounding,true);
A.equal(rows[2].printed_or_matches_exp_beta_to_rounding,false);
A.equal(rows[0].reported_or_matches_center_to_rounding,false);
A.equal(npairs,9); A.equal(closePooled,9); A.equal(closeWelch,0);
A.deepEqual([j.item_count*j.item_min,j.item_count*j.item_max],j.printed_score_range);
process.stdout.write(JSON.stringify({table3:rows,pac_group_check:groupCheck},null,2)+'\n');
