import {pathToFileURL} from 'node:url';
import {readFileSync} from 'node:fs';

const sum=a=>a.reduce((x,y)=>x+y,0);
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const round=(x,n=6)=>Number(x.toFixed(n));
function check(ok,msg){if(!ok)throw Error(msg);}
function countAtOneDigit(n,p){
  const k=Math.round(10*p); 
  return Array.from({length:n+1},(_,i)=>i).filter(i=>{
    const twiceScaled=2000*i;
    return (2*k-1)*n<=twiceScaled&&twiceScaled<(2*k+1)*n;
  });
}
export function verify(v){
  const t=v.trial,c=v.domestic_study,a=v.society,p=v.checkpoints;
  const n=sum(t.randomized),treated=sum(t.treated),l=c.cr+c.pr;
  check(c.age_bounds_years[0]>=18&&t.age_bounds_years.every(x=>x[0]>=18),'adult aggregate');
  check(same([sum([c.cr,c.pr,c.stable,c.progressive]),c.all_evaluable],[c.cohort,c.cohort]),'same Beijing population');
  const c1=countAtOneDigit(c.all_evaluable,c.results_orr_percent),c2=countAtOneDigit(c.all_evaluable,c.discussion_orr_percent);
  check(same(c1,[l])&&!c2.length,'displayed ORR arithmetic');
  check(c.discussion_pfs_months-c.results_pfs_months===1,'PFS point estimations');
  check(c.cited_trial_count===n&&same(c.cited_trial_os,t.final_os_months)&&c.cited_trial_os_p===round(t.final_os_p,2),'EMBRACE positive controls');
  check(t.phase===p.asco_2010_annual_report.study_phase&&t.phase===p.jebm_2011.study_phase&&a.trial_phase!==t.phase,'phase labels');
  check(same(a.os_months,p.jebm_2011.os_months)&&same(a.os_months,p.asco_2010_annual_report.os_months)&&!same(a.os_months,t.final_os_months),'mature/early OS terms');
  check(same(a.pfs_months,p.fda_2010_independent.pfs_months)&&a.pfs_p===p.asco_abstract.pfs_p&&!same(a.pfs_months,p.asco_abstract.pfs_months)&&a.pfs_p!==p.fda_2010_independent.pfs_p,'PFS version field agreement pattern');
  return {
    trial:t.id,randomized:n,treated,total_difference:n-treated,
    local_adult_cohort:{n:c.cohort,responses:l,computed_orr_percent:round(100*l/c.all_evaluable),printed_result_orr_percent:c.results_orr_percent,printed_discussion_orr_percent:c.discussion_orr_percent,integer_candidates_for_result:c1,integer_candidates_for_discussion:c2,pfs_results:[c.results_pfs_months,c.results_pfs_ci],pfs_discussion:[c.discussion_pfs_months,c.discussion_pfs_ci],pfs_point_delta_months:c.discussion_pfs_months-c.results_pfs_months},
    trial_phase:{domestic_society:a.trial_phase,author:t.phase,early_os:a.os_months,mature_os:t.final_os_months},
    pfs_versions:{society:[a.pfs_months,a.pfs_p],meeting:[p.asco_abstract.pfs_months,p.asco_abstract.pfs_p],fda_independent_review:[p.fda_2010_independent.pfs_months,p.fda_2010_independent.pfs_p]}
  };
}
if(typeof process!=='undefined'&&process.argv[1]&&import.meta.url===pathToFileURL(process.argv[1]).href){
  console.log(JSON.stringify(verify(JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'))),null,2));
}
