import {readFileSync} from "node:fs";

function run(d) {
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const check=(ok,label)=>{if(!ok)throw Error(label)};
  const total=a=>a.reduce((z,v)=>z+v,0);
  const pac=d.pacce, p=pac.cited_author_abstract, s=pac.coauthor_separate_report, pc=pac.cn_review_p4_table1, body=pac.cn_review_same_text;
  const n_strata=[total(s.oxaliplatin_arm_n),total(s.irinotecan_arm_n)];
  const n_all_by_arm=s.oxaliplatin_arm_n.map((n,i)=>n+s.irinotecan_arm_n[i]);
  check(same(n_strata,p.randomized_strata_n)&&same(n_strata,pc.number_by_arm),"PACCE numbers are the two cohorts");
  check(total(n_all_by_arm)===total(n_strata),"PACCE total");
  const cn_minus_named_ox=pc.number_by_arm.map((n,i)=>n-s.oxaliplatin_arm_n[i]);
  const cn_minus_named_all=pc.number_by_arm.map((n,i)=>n-n_all_by_arm[i]);
  const pfs_match=same(pc.pfs_median_months,p.final_pfs_median_months)&&same(body.pfs_median_months,p.final_pfs_median_months);
  const response_match=same(pc.response_pct,s.oxaliplatin_response_pct);
  const body_os_match=same(body.os_median_months,p.final_os_median_months);
  check(pfs_match&&body_os_match&&response_match&&!same(pc.os_median_months,p.final_os_median_months),"PACCE endpoint fingerprints");
  const ca=d.cairo2, co=ca.original_formal_abstract, cc=ca.cn_review_p4_table1, cu=ca.separate_long_term_author_report;
  const ca_round_match=same(co.randomized_n,cc.number_by_arm)&&same(co.pfs_median_months,cc.pfs_median_months)&&co.pfs_p===cc.pfs_p;
  check(ca_round_match&&total(co.randomized_n)===co.randomized_total&&total(cu.eligible_n)===cu.eligible_total,"CAIRO2 positive control");
  check(same(cc.os_median_months,cu.first_version_os_median_months),"CAIRO2 first OS pair");
  const b=d.bond2, bc=b.cn_review_p4_table1, bo=b.corrected_pub_abstract, be=b.original_online_as_quoted_in_publishers_correction;
  const n=bo.reported_n[1];
  const match=(percent,tiesEven)=>Array.from({length:n+1},(_,v)=>v).filter(k=>{
    const twice=200*k, lo=(2*percent-1)*n, hi=(2*percent+1)*n;
    return tiesEven ? ((twice>lo&&twice<hi)||((twice===lo||twice===hi)&&percent%2===0)) : (twice>=lo&&twice<hi);
  });
  const a20=match(bo.response_pct[1],false), a22=match(bc.response_pct[1],false), a22even=match(bc.response_pct[1],true), a23=match(be.response_pct[1],false);
  check(same(a20,[8])&&same(a22,[])&&same(a22even,[9])&&same(a23,[9]),"BOND-2 rounding contrast");
  check(same(bc.reported_n,bo.reported_n)&&same(bc.ttp_median_months,bo.ttp_median_months)&&same(bc.os_median_months,bo.os_median_months)&&bc.response_pct[0]===bo.response_pct[0],"BOND-2 positive control");
  return {
    pacce:{n_strata,n_total:total(n_strata),n_ox_by_randomized_arm:s.oxaliplatin_arm_n,n_iri_by_randomized_arm:s.irinotecan_arm_n,n_all_by_arm,cn_minus_named_ox,cn_minus_named_all,pfs_match,response_match,cn_body_os_matches_final:body_os_match,cn_table_os:pc.os_median_months,final_os:p.final_os_median_months},
    cairo2:{n_randomized:co.randomized_total,n_eligible:cu.eligible_total,arm_differences:co.randomized_n.map((n,i)=>n-cu.eligible_n[i]),pfs_and_randomized_arm_values_match:ca_round_match},
    bond2:{n_control:n,control_orr_original_online:be.response_pct[1],control_orr_corrected:bo.response_pct[1],control_orr_cn_table:bc.response_pct[1],possible_success_counts_under_half_up:{for_20:a20,for_22:a22,for_23:a23},possible_22_under_half_even:a22even}
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v),null,2)+"\n");
