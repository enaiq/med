import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

function check(ok,msg){if(!ok)throw Error(msg);}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const dec=(x,p=4)=>Number(x.toFixed(p));
const diff=a=>dec(a[0]-a[1],1);
const orderIn=(from,to,vec)=>to.map(n=>vec[from.indexOf(n)]);
const band=x=>[x-.005,x+.005];
const geo=(a,b)=>Math.sqrt(a*b);
const geoband=c=>[geo(band(c[0])[0],band(c[1])[0]),geo(band(c[0])[1],band(c[1])[1])];
const intersect=(a,b)=>Math.max(a[0],b[0])<Math.min(a[1],b[1]);

export function verify(v){
  const t=v.trial,a=v.park_2016,b=v.paz_ares_2017,c=v.domestic_2021_table_2,d=v.domestic_2022_table_4,e=v.domestic_2023_guideline,f=v.published_2025_same_upper;
  const n=t.randomized[0]+t.randomized[1];
  check(eq(t.randomized,c.n)&&n===d.n&&t.adult_floor_years===18,'randomized counts and age');
  check(eq(a.pfs_months,b.pfs_months)&&eq(a.ttf_months,b.ttf_months),'longitudinal median controls');
  check(c.pfs_months[0]===a.ttf_confidence_months[0][0]&&c.pfs_months[1]===a.pfs_months[1],'TTF lower endpoint fingerprint');
  check(eq(c.ttf_months,a.ttf_months)&&eq(c.os_months,b.os_months),'2021 table controls');
  const dPfs=orderIn(d.order,t.order,d.pfs_months);
  const dTtf=orderIn(d.order,t.order,d.ttf_months);
  const dOs=orderIn(d.order,t.order,d.os_months);
  const dObserved=[diff(dPfs),diff(dTtf),diff(dOs)];
  check(eq(dObserved,d.difference_afat_minus_gefit)&&eq(dPfs,a.pfs_months)&&eq(dOs,b.os_months),'2022 types, arm labels and other outcomes');
  check(eq([...dTtf].reverse(),a.ttf_months)&&diff(dTtf)===-diff(a.ttf_months),'TTF signs');
  check(eq(e.pfs_months,a.pfs_months)&&eq(e.os_months,b.os_months)&&e.os_hr===b.os_hr&&e.os_p===b.os_p&&e.os_ci[0]===b.os_ci[0],'2023 orthogonal controls');
  check(eq(e.os_ci,f.os_ci)&&e.os_ci[1]!==b.os_ci[1],'upper endpoint and another published instance');
  const hrBound=band(b.os_hr), cGeo=geoband(e.os_ci), sGeo=geoband(b.os_ci);
  check(intersect(sGeo,hrBound)&&!intersect(cGeo,hrBound),'conditional rounded symmetric log-interval check');
  return {
    trial:t.identifier, phase:t.phase,n,
    table_2:{domestic_mPFS:c.pfs_months,formal_mPFS:a.pfs_months,afat_median_difference_months:dec(c.pfs_months[0]-a.pfs_months[0],1),same_numeral_as_formal_afat_mTTF_ci_lower:a.ttf_confidence_months[0][0],other_arm_pfs_ttf_os_checks:true},
    table_4:{order:t.order,domestic_TTF:dTtf,author_TTF:a.ttf_months,domestic_differences:{PFS:dObserved[0],TTF:dObserved[1],OS:dObserved[2]},author_TTF_difference:diff(a.ttf_months),domestic_TTF_minus_author_difference:dec(diff(dTtf)-diff(a.ttf_months),1)},
    guideline:{os_cutoff:b.os_cutoff,domestic_ci:e.os_ci,formal_ci:b.os_ci,upper_endpoint_difference:dec(e.os_ci[1]-b.os_ci[1],2),shared_point_estimate_and_p:[e.os_hr,e.os_p],conditional_rounded_log_midpoint_intervals:{domestic:cGeo.map(x=>dec(x,6)),formal:sGeo.map(x=>dec(x,6)),printed_hr:hrBound.map(x=>dec(x,6))},same_range_in_other_2025_review:true}
  }
}
if(typeof process!=='undefined'&&process.argv[1]&&import.meta.url===pathToFileURL(process.argv[1]).href){
  console.log(JSON.stringify(verify(JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'))),null,2));
}
