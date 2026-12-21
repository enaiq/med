import {readFileSync} from "node:fs";

function run(d) {
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const check=(x,s)=>{if(!x)throw Error(s)};
  const sum=a=>a.reduce((x,y)=>x+y,0);
  const actual=(n,m)=>Number((100*n/m).toFixed(8));
  const shows=(n,m,p,k)=> {
    const z=BigInt(10**k), a=200n*z*BigInt(n), b=BigInt(m), t=BigInt(Math.round(p*10**k));
    return a>=(2n*t-1n)*b&&a<(2n*t+1n)*b;
  };
  const integerCandidates=(max,f)=>Array.from({length:max},(_,k)=>k+1).filter(f);
  const e=d.e5194,x=e.report_2024,q=e.later_2015_author_report,cn=e.beijing_cn_2015;
  const old=sum(e.first_2009_author_abstract.eligible_n), n=sum(x.n), b=sum(x.event_n), i=sum(x.invasive_event_n);
  check(b===x.body_ibe_total&&i===x.body_invasive_n&&n===665,"E5194 totals");
  const pooledDenoms=integerCandidates(1000,m=>shows(b,m,x.body_ibe_total_pct,1));
  check(!pooledDenoms.includes(n)&&pooledDenoms.includes(old),"E5194 15.5 display");
  const iAbstract=shows(i,b,x.abstract_share_invasive_pct,0), iBody=shows(i,b,x.body_share_invasive_pct,0);
  check(iAbstract&&!iBody,"E5194 abstract/body comparison");
  check(Object.keys(cn).every(k=>same(cn[k],q[k]))&&shows(q.invasive_ibe_count,q.ibe_count,q.share_invasive_pct,0),"2015 concordance");
  const r=d.rtog9804,g=r.cn_guideline_2025,m=r.main_2021,a=r.almeida_2024_table3,c=r.cn_professional_article_2021;
  check(same(c.trial_report_numbers,m.fifteen_year_ibr_pct)&&c.ibr_hr===m.ibr_hr&&c.ibr_p===m.ibr_p,"RTOG 9804 reference fingerprint");
  check(sum(g.randomized_n)===m.randomized_total&&m.ibr_hr===g.ibr_hr&&m.ibr_p===g.ibr_p,"RTOG 9804 consensus agreement");
  const nc=r.combined_analysis_positive_control;
  const a0=integerCandidates(nc.n[0],k=>shows(k,nc.n[0],nc.tamoxifen_by_source_pct[0],1));
  const a1=integerCandidates(nc.n[1],k=>shows(k,nc.n[1],nc.tamoxifen_by_source_pct[1],1));
  check(a0.length===1&&a1.length===1&&sum(nc.n)===nc.reported_n&&shows(a0[0]+a1[0],nc.reported_n,nc.shown_pooled_pct,1),"combined source positive control");
  return {
    e5194:{current_total:n,earlier_eligible_total:old,overall_event_count:b,invasive_event_count:i,crude_share_overall_current_pct:actual(b,n),same_numerator_over_earlier_total_pct:actual(b,old),candidate_denominators_for_15_5_to_1dp:pooledDenoms,invasive_among_events_pct:actual(i,b),abstract_52_matches_rounding:iAbstract,body_51_matches_rounding:iBody,body_51_matches_truncation:Math.trunc(actual(i,b))===x.body_share_invasive_pct,matching_2015_cn_relay:true},
    rtog9804:{randomized_n:sum(g.randomized_n),separate_analysis_n:sum(g.represented_analysis_n),clinical_breast_cancer_table3_n_minus_randomized:a.number_column-m.randomized_total,professional_article_matches_trial_outcome_numbers:true,pooled_2026_n:sum(nc.n),pooled_tamoxifen_candidate_counts:[a0[0],a1[0]],pooled_tamoxifen_crude_pct:actual(a0[0]+a1[0],nc.reported_n)}
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v),null,2)+"\n");
