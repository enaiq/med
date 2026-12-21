import {readFileSync} from "node:fs";
function main(d) {
  const wholeTenth = (k,n) => Math.floor((2000*k+n)/(2*n));
  const possibilities=(z,max)=>Array.from({length:max},(_,i)=>i+1).flatMap(n=>Array.from({length:n+1},(_,k)=>k).filter(k=>wholeTenth(k,n)===z).map(k=>[k,n]));
  const equal=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const f=d.trial.final, c=d.cn2026;
  const common=[];
  const combined=[];
  for(let i=0;i<2;i++){
    const rr=possibilities(Math.round(10*c.orr4_pct[i]),f.n[i]);
    const cr=possibilities(Math.round(10*c.cr_pct[i]),f.n[i]);
    common.push(rr.map(v=>v[1]).filter(n=>cr.some(v=>v[1]===n)));
    combined.push({ORR4:rr,CR:cr});
  }
  const controls={
   original_orr4_reproduced:f.orr4_n.every((k,i)=>wholeTenth(k,f.n[i])===Math.round(10*f.orr4_pct[i])),
   original_cr_reproduced:f.cr_n.every((k,i)=>wholeTenth(k,f.n[i])===Math.round(10*f.cr_pct[i])),
   exact_2026_orr4:equal(c.orr4_pct,f.orr4_pct),exact_2026_cr:equal(c.cr_pct,f.cr_pct),
   exact_2024_orr4:equal(d.cn2024.orr4_pct,f.orr4_pct),
   actual_randomized_matches_2024:d.cn2024.trial_n_print===d.trial.randomized,
   efficacy_matches_2023_print:d.cn2023.trial_n_print_as_enrolled_then_randomized===d.trial.efficacy,
   whole_arms_total_128:f.n.reduce((x,y)=>x+y,0)===d.trial.efficacy,
   all_conditions_match_64_only:common.every(x=>equal(x,[64]))
  };
  if (!Object.values(controls).every(Boolean)) throw new Error("check failed");
  return {
   denominators:{randomized:d.trial.randomized,efficacy:d.trial.efficacy,delta:d.trial.randomized-d.trial.efficacy,actual_mf_efficacy:d.trial.efficacy_histology.MF,min_claimed_two_mf_arms:common[0][0]+common[1][0]},
   ordinary_nearest_tenth_same_denominator_by_arm:combined,common_n_by_arm:common,
   threshold:{cn_print_pct:c.qualifying_cd30_pct_print,regulatory_pct:d.trial.qualifying_cd30_pct,delta_pp:d.trial.qualifying_cd30_pct-c.qualifying_cd30_pct_print},
   published_pfs_months:{domestic_mf_sentence:c.median_pfs_months_print,final_overall:f.overall_median_pfs_months},
   early_orr4_values:d.trial.earlier.orr4_n.map((k,i)=>wholeTenth(k,d.trial.earlier.n[i])/10),controls
  };
}
const d=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));console.log(JSON.stringify(main(d),null,2));
