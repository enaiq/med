import {readFileSync} from "node:fs";
function main(d) {
  const [a,b,c]=["A","B","C"].map(k=>d.trial.arms[k]);
  const stat=d.cn2023.stats;
  const [m0,m1]=stat;
  const r=(n)=>Number(n.toFixed(6));
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const whole=(n,p)=>Array.from({length:n+1},(_,i)=>i).filter(i=>Math.floor((200*i+n)/(2*n))===p);
  const candidates={B:whole(b.n,b.pcr_pct),C:whole(c.n,c.pcr_pct)};
  const crude=candidates.B.flatMap(i=>candidates.C.map(j=>r(i*(c.n-j)/((b.n-i)*j))));
  const triples=d.efs.official.map(({hr,ci})=>[hr,...ci]);
  const controls={
    first_two_equals_cn_claim:a.n+b.n===d.cn2020.trial_total_print,
    three_equals_original:a.n+b.n+c.n===d.trial.randomized_total,
    pcr_order_equals_2020:same([a.pcr_pct,b.pcr_pct,c.pcr_pct],d.cn2020.pcr_pct),
    table1_two_counts:same([b.n,c.n],d.positive_control_cn_2024.n),
    table1_two_pcr:same([b.pcr_pct,c.pcr_pct],d.positive_control_cn_2024.pcr_pct),
    meta_trial_count_matches_2020:d.meta.studies===d.cn2020.meta_trials_print,
    exact_meta_values_2020:same(d.cn2020.meta_display,d.meta.stats),
    exact_meta_values_2023:same(stat,d.meta.stats),
    exact_survival_numeric_tuples_2024:same(triples,d.efs.cn2024.comparison_tuples)
  };
  if (!Object.values(controls).every(Boolean)) throw new Error("published correspondence check failed");
  return {
    randomization:{three:a.n+b.n+c.n,first_two:a.n+b.n,omitted_from_printed_total:(a.n+b.n+c.n)-d.cn2020.trial_total_print},
    pcr:{pooled_trials:d.meta.studies,pooled_n:d.meta.n,trial_two_arms_n:b.n+c.n,pooled_gap_pp:r(m1-m0),trial_two_arm_printed_gap_pp:b.pcr_pct-c.pcr_pct,
      integer_candidates_if_whole_percent_half_up:candidates,rough_crude_OR_on_those_candidates:crude},
    survival:{roles:d.efs.official.map(({comparison,analysis,p})=>({comparison,analysis,P:p})),arm_label_pair:[d.efs.cn2024.label_print,d.efs.cn2024.correct_drug]},
    controls
  };
}
const d=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));console.log(JSON.stringify(main(d),null,2));
