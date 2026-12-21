"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const a=x.lee2018,n=a.group_sizes,e=a.summary_rounding_halfwidth,ep=a.p_rounding_halfwidth;
const sum=(z)=>z.reduce((u,v)=>u+v,0), fTail=(F,d)=>(1+2*F/d)**(-d/2);
const round=(x,d)=>Number(x.toFixed(d)), out12=v=>round(v,12);
const intervalOverlap=(a,b,c,d)=>a<d&&b>=c;
function classical(m,s,n) {
  const N=sum(n),d=N-3,g=sum(m.map((x,i)=>x*n[i]))/N;
  const v=sum(m.map((x,i)=>n[i]*(x-g)**2)),u=sum(s.map((x,i)=>(n[i]-1)*x*x));
  const F=(v/2)/(u/d);
  return {df:[2,d],F,p:fTail(F,d)};
}
function enclosure(m,s,n) {
  const N=sum(n),d=N-3;let bl=0,bh=0;
  for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
    const r=Math.abs(m[i]-m[j]), w=n[i]*n[j]/N;
    bl+=w*Math.max(0,r-2*e)**2;bh+=w*(r+2*e)**2;
  }
  const sl=sum(s.map((x,i)=>(n[i]-1)*(x-e)**2)),sh=sum(s.map((x,i)=>(n[i]-1)*(x+e)**2));
  const fl=bl/2/(sh/d),fh=bh/2/(sl/d);
  return [fTail(fh,d),fTail(fl,d)];
}
function welch(m,s,n) {
  const w=n.map((k,i)=>k/s[i]**2),W=sum(w),g=sum(m.map((x,i)=>x*w[i]))/W;
  const h=sum(w.map((x,i)=>(1-x/W)**2/(n[i]-1)));
  const F=sum(m.map((x,i)=>w[i]*(x-g)**2))/(2*(1+h/4)),df=8/(3*h);
  return {F:out12(F),df:[2,out12(df)],p:out12(fTail(F,df))};
}
const rowResults = a.rows.map(r=>{
  const z=classical(r.means,r.sample_sds,n), [l,h]=enclosure(r.means,r.sample_sds,n);
  let witness=null;
  // One explicit real-valued witness in the interior of the rounding windows.
  // These are synthetic group summaries only, never participant observations.
  for(let j=0;j<64;j++){
    const sgn=(i)=>j&(1<<i)?1:-1;
    const m=r.means.map((x,i)=>x+(e-1e-6)*sgn(i));
    const s=r.sample_sds.map((x,i)=>x+(e-1e-6)*sgn(i+3));
    const p=classical(m,s,n).p;
    if(p>=r.printed_p-ep&&p<r.printed_p+ep){witness={means:m.map(x=>round(x,6)),sample_sds:s.map(x=>round(x,6)),p:out12(p)};break;}
  }
  return {id:r.id,printed:r.printed_p,df:z.df,F:out12(z.F),p:out12(z.p),
    independent_rounding_outer_p:[out12(l),out12(h)],
    printed_p_window_overlaps_outer:intervalOverlap(l,h,r.printed_p-ep,r.printed_p+ep),synthetic_rounded_summary_witness:witness};
});
const main=a.rows.find(r=>r.id==="total_post");
let ng=0,mmax=0,maxGroups=[];
for(let i=2;i<=n[0];i++)for(let j=2;j<=n[1];j++)for(let k=2;k<=n[2];k++){
  const m=[i,j,k],N=sum(m),[l,h]=enclosure(main.means,main.sample_sds,m);
  if(!intervalOverlap(l,h,main.printed_p-ep,main.printed_p+ep))continue;
  ng++;
  if(N>mmax){mmax=N;maxGroups=[];}
  if(N===mmax)maxGroups.push(m);
}
const b=x.chan_au_2006;
const result={rowResults,welch_total_post_at_reported_centers:welch(main.means,main.sample_sds,n),
  additional_conditional_screen:{tested_sizes_capped_by_original_group_counts:n,
    compatible_outer_enclosure_count:ng,maximum_total_n_among_necessary_candidates:mmax,
    lists_at_maximum: maxGroups},
  formal_HKMJ:{HKLLT_n:b.HKLLT.normal_comparison+b.HKLLT.AD,
    DRS_n:b.DRS.normal_comparison+b.DRS.AD,published_total:b.total,
    DRS_adjusted_sensitivity_percent:b.DRS.age_education_adjusted_sensitivity_percent}};
if(rowResults.filter(q=>q.synthetic_rounded_summary_witness!==null).length!==5||
  rowResults.find(q=>q.id==="total_post").printed_p_window_overlaps_outer||
  mmax!==60||result.formal_HKMJ.HKLLT_n+result.formal_HKMJ.DRS_n!==b.total||
  sum(n)!==a.n_completed)throw new Error("expected observations did not reproduce");
console.log(JSON.stringify(result,null,2));
