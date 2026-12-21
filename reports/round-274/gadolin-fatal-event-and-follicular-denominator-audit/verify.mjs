import { readFileSync } from 'node:fs';
function audit(e){
  const p=e.printed,a=p.author_2018,b=p.author_2016_april_1;
  const eq=(x,y)=>x.length===y.length&&x.every((v,i)=>v===y[i]);
  const sum=x=>x.reduce((a,b)=>a+b,0);
  const pct=a.itt_n.map((n,i)=>Math.round(a.itt_pfs_event_n[i]*1000/n)/10);
  return {itt_total:sum(a.itt_n), fl_total:sum(a.fl_n),
    printed_pfs_event_percent:pct, printed_event_rates_match:eq(pct,a.itt_pfs_event_pct),
    mediasci_pfs_label_matches_trial_event_count:eq(p.medsci.available_pfs_label_n,a.itt_pfs_event_n),
    mediasci_fatal_label_matches_attribution_count:eq(p.medsci.fatal_ae_label_n,a.death_considered_treatment_related),
    mediasci_fatal_label_matches_all_grade5_count:eq(p.medsci.fatal_ae_label_n,a.safety_fatal_ae_n),
    all_grade5_minus_domestic_labeled_count:a.safety_fatal_ae_n.map((n,i)=>n-p.medsci.fatal_ae_label_n[i]),
    mediasci_serious_AE_rates_control:eq(p.medsci.serious_ae_pct,a.serious_ae_pct),
    conference_numbers_match_fl_arm_n:eq(p.digital_pathology.same_sentence_arm_n,b.fl_n),
    conference_pfs_values_match_itt:eq(p.digital_pathology.same_sentence_median_pfs_months,b.itt_median_pfs),
    conference_pfs_values_match_fl:eq(p.digital_pathology.same_sentence_median_pfs_months,b.fl_median_pfs),
    early_trial_n:sum(p.early_author.randomized_n)
  };
}
const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(audit(evidence),null,2)+'\n');
