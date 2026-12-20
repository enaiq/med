'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const source=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const sum=x=>x.reduce((a,b)=>a+b,0);
const r6=x=>+x.toPrecision(11);
function pearson(m,n){
  const a=sum(m)/m.length;
  return sum(m.map(v=>(v-a)**2))*(1/a+1/(n-a));
}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x}
function maxmin(v){return [r6(Math.min(...v)),r6(Math.max(...v))]}
function paired(b,c,n){
  const few=[];
  for(let h=Math.max(0,b+c-n);h<=Math.min(b,c);h++){
    const d=b+c-2*h,l=Math.min(b,c)-h;
    const p=sum(Array.from({length:l+1},(_,i)=>choose(d,i)))/2**d;
    few.push({d,one:p,two:Math.min(1,2*p)});
  }
  return {n_discordant_allowed:[...new Set(few.map(x=>x.d))].sort((a,b)=>a-b),
    smaller_exact_one_sided_p_range:maxmin(few.map(x=>x.one)),
    exact_two_sided_p_range:maxmin(few.map(x=>x.two))};
}
function qFromMargins(n,v){
  // Enumerate only possible counts of shared negative ratings implied by aggregate marginals.
  // These are synthetic compatibility checks, not observed joint counts.
  const total=sum(v);
  const possible=new Set();
  const qNum=2*(3*sum(v.map(x=>x*x))-total*total);
  for(let triple=0;triple<=Math.min(...v);triple++)
  for(let ab=0;ab<=Math.min(v[0],v[1])-triple;ab++)
  for(let ac=0;ac<=Math.min(v[0],v[2])-triple;ac++)
  for(let bc=0;bc<=Math.min(v[1],v[2])-triple;bc++){
    const s=[v[0]-triple-ab-ac,v[1]-triple-ab-bc,v[2]-triple-ac-bc];
    const doubles=ab+ac+bc;
    if(s.some(x=>x<0)||sum(s)+doubles+triple>n)continue;
    const den=3*total-(sum(s)+4*doubles+9*triple);
    if(den>0)possible.add(den);
  }
  const vals=[...possible].map(d=>qNum/d);
  return {n_distinct_Q_values:possible.size,denominator_range:maxmin([...possible]),
    Q_range:maxmin(vals),asymptotic_df2_survival_p_range:maxmin(vals.map(x=>Math.exp(-x/2)))};
}
const rows=source.publications.map(p=>{
  const m=p.positive, n=p.n, complement=m.map(x=>n-x);
  const chi=pearson(m,n);
  return {key:p.key,n,public_margins:m,
    observed_percent_per_form:m.map(x=>r6(100*x/n)),
    independent_groups_pearson_chi_square:r6(chi),
    independent_df2_survival_P:r6(Math.exp(-chi/2)),
    same_people_Cochran_Q:qFromMargins(n,complement),
    exact_paired_memory_vs_depression:paired(complement[0],complement[1],n),
    exact_paired_memory_vs_disruptive:paired(complement[0],complement[2],n)};
});
const c=source.cubic, r=+c.reported_R_squared,n=c.conditional_complete_n,k=c.polynomial_slopes;
const f=(r,n,k)=>(r/(1-r))*((n-k-1)/k);
const a={ordinary_total_F_from_printed_R_squared:r6(f(r,n,k)),
  ordinary_total_F_closed_rounding_range:maxmin([f(r-.0005,n,k),f(r+.0005,n,k)]),
  conservative_upper_F_if_n_le_153_and_at_least_one_slope:r6(f(r+.0005,n,1)),
  ordinary_implied_R_squared_at_printed_F:r6(k*+c.reported_F/(k*+c.reported_F+n-k-1))};
assert.equal(rows[0].independent_groups_pearson_chi_square.toFixed(3),"15.311");
assert.deepEqual(rows[1].exact_paired_memory_vs_depression.exact_two_sided_p_range,[.25,.375]);
assert.deepEqual(rows[1].exact_paired_memory_vs_disruptive.exact_two_sided_p_range,[.125,.21875]);
assert.deepEqual(rows[1].same_people_Cochran_Q.Q_range,[2.6,6.5]);
assert(a.conservative_upper_F_if_n_le_153_and_at_least_one_slope<59);
process.stdout.write(JSON.stringify({per_publication:rows,cubic_ordinary_OLS_conditional:a},null,2)+'\n');
