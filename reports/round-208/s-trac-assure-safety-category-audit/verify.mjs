import {readFileSync} from "node:fs";

function run(d) {
  const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const require=(ok,label)=>{if(!ok)throw Error(label)};
  const pct=(n,m)=>100*n/m;
  const decimal=(x)=>Number(x.toFixed(6));
  const shown=(n,m,places)=> {
    const a=BigInt(n)*BigInt(100*10**places), b=BigInt(m);
    return Number((2n*a+b)/(2n*b)) / 10**places;
  };
  const sum=x=>x.reduce((a,b)=>a+b,0);
  const s=d.s_trac, f=s.fda_hosted_sponsor_ma42, a=d.assure, h=a.first_author_abstract;
  const cats=["any_ae","serious_ae","ae_dose_reduction","ae_temporary_stop","ae_permanent_stop"];
  const fda_rows=cats.map(k=>{
    const n=f[k+"_n"];
    const shown_1dp=n.map((v,i)=>shown(v,f.safety_n[i],1));
    require(eq(shown_1dp,f[k+"_pct"]),k);
    return {category:k,numerator:n,denominator:f.safety_n,rate_pct:n.map((v,i)=>decimal(pct(v,f.safety_n[i]))),shown_1dp};
  });
  const matched_rows=fda_rows.filter(r=>eq(r.shown_1dp,s.cn_consensus.p2_any_ae_pct_as_label)).map(r=>r.category);
  require(eq(matched_rows,["ae_dose_reduction"]),"S-TRAC source match");
  const absolute_gaps=f.any_ae_n.map((n,i)=>decimal(pct(n-f.ae_dose_reduction_n[i],f.safety_n[i])));
  const central_dfs_exact=["central_dfs_median_years","central_dfs_hr","central_dfs_ci","central_dfs_p"].every(k=>eq(s.first_author_report[k],s.cn_consensus[k]));
  require(central_dfs_exact,"S-TRAC DFS positive control");
  require(sum(h.randomized_n)===h.randomized_total && h.randomized_total===a.cn_consensus.randomized_total,"ASSURE randomized total");
  require(h.earlier_enrolled_total===a.cn_consensus.earlier_enrolled_total,"ASSURE earlier enrollment positive control");
  const actual_pct=h.early_stop_n.map((n,i)=>decimal(pct(n,h.early_stop_den[i])));
  const shown_0dp=h.early_stop_n.map((n,i)=>shown(n,h.early_stop_den[i],0));
  require(eq(shown_0dp,h.early_stop_pct),"ASSURE printed ranks");
  const chinese_pair=a.cn_consensus.temporary_interruption_pct_in_named_order;
  require(eq([...shown_0dp].reverse(),chinese_pair),"ASSURE reverse match");
  const u=a.update_in_arm_order, ucn=a.cn_update_in_print_order;
  const uindex=ucn.arm_order.map(x=>a.arm_order.indexOf(x));
  const update_five_years_both_match=["dfs_5y_pct","os_5y_pct"].every(k=>eq(uindex.map(i=>u[k][i]),ucn[k]));
  require(sum(u.high_risk_n)===u.high_risk_total && u.high_risk_total===ucn.high_risk_total && update_five_years_both_match,"ASSURE higher-risk update positive control");
  return {
    strac:{randomized_high_risk_total:s.first_author_report.randomized_high_risk_total,safety_total:sum(f.safety_n),fda_rows,chinese_percentage_matches:matched_rows,any_ae_minus_specific_ae_pp:absolute_gaps,central_dfs_exact},
    assure:{randomized_total:h.randomized_total,earlier_enrolled_total:h.earlier_enrolled_total,early_two_reported_arms_n:sum(h.early_stop_den),actual_pct,shown_0dp,chinese_pair,pairs_are_reversed:true,arm_1_minus_arm_2_original_pp:decimal(pct(h.early_stop_n[0],h.early_stop_den[0])-pct(h.early_stop_n[1],h.early_stop_den[1])),arm_1_minus_arm_2_print_pp:chinese_pair[0]-chinese_pair[1],high_risk_total:u.high_risk_total,update_five_years_both_match}
  };
}

const v = JSON.parse(readFileSync(new URL("./source-values.json", import.meta.url), "utf8"));
process.stdout.write(JSON.stringify(run(v),null,2)+"\n");
