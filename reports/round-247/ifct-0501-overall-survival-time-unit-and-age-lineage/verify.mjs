import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

// Ordinary published two-arm aggregate arithmetic only.
function oneDecimalCandidates(n,p) {
  const p10=Math.round(10*p);
  return Array.from({length:n+1},(_,k)=>k)
    .filter(k=>(2*p10-1)*n<=2000*k && 2000*k<(2*p10+1)*n);
}
function pearson(a,b,c,d) {
  return (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
}
function upperOneDf(x) {
  const z=Math.sqrt(x), m=4096, h=z/m;
  const f=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
  let sum=f(0)+f(z);
  for(let j=1;j<m;j++) sum+=(j%2?4:2)*f(j*h);
  return 1-2*h*sum/3;
}
const rnd=(x,n=6)=>Number(x.toFixed(n));
export function compute(v) {
  const T=v.trial,C=v.chen2016,R=v.repost2019,G=v.consensus2022,F=v.french_registry;
  const aligned=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  assert.equal(T.n_randomized.reduce((s,x)=>s+x,0),T.n_overall);
  const dcrCandidate=T.n_randomized.map((n,i)=>oneDecimalCandidates(n,G.dcr_pct[i]));
  const [a,c]=dcrCandidate.map(x=>x[0]), [n,m]=T.n_randomized;
  const chi=pearson(a,n-a,c,m-c), p=upperOneDf(chi);
  assert.deepEqual(dcrCandidate,[[147],[127]]);
  assert.equal(rnd(p,3),G.dcr_p);
  const osGap=a=>rnd(a[0]-a[1],1);
  return {
    randomized_total:T.n_randomized.reduce((a,b)=>a+b,0),
    formal_2016:{both_numeric_medians_match:aligned(C.os_medians,T.os.median),units:[C.unit,T.os.unit],both_reported_p_upper_match:C.p_upper===T.os.p_upper},
    attributed_repost_2019:{control_median_repost_minus_original:rnd(R.os_medians[1]-T.os.median[1],1),month_gaps_repost_and_original:[osGap(R.os_medians),osGap(T.os.median)],doublet_median_matches:R.os_medians[0]===T.os.median[0],hr_matches:R.hr===T.os.hr,hr_ci_matches:aligned(R.ci,T.os.ci),p_upper_matches:R.p_upper===T.os.p_upper,one_year_survival_points_match:aligned(R.one_year_pct,T.os.one_year_pct),one_year_survival_ci_endpoints_match:aligned(R.one_year_ci_pct,T.os.one_year_ci_pct)},
    formal_2022:{printed_lower_bound:G.age_boundary_operator+G.age_threshold,registry_lower_bound:(F.minimum_inclusive?"≥":">")+F.age_interval[0],boundary_age_70_in_published_eligibility:F.minimum_inclusive&&F.age_interval[0]===70,age_70_observed_count:null,total_and_median_age_match:G.case_n===T.n_overall&&G.median_age===T.age.median,os_month_medians_match:aligned(G.os_medians,T.os.median),pfs_month_medians_match_independent_control:aligned(G.pfs_medians,v.independent_pfs_control.pfs_medians)},
    conditional_dcr:{assumption:"unit integer counts on randomized arm denominators and ordinary one-decimal rounding",numerator_candidates:dcrCandidate,rows:[[a,n-a],[c,m-c]],percentages:[rnd(100*a/n),rnd(100*c/m)],pearson_chi_square:rnd(chi),pearson_p:rnd(p),p_to_three:rnd(p,3)}
  };
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url){
  const data=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
  const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
  const got=compute(data);
  assert.deepEqual(got,expected);
  process.stdout.write(JSON.stringify(got,null,2)+'\n');
}
