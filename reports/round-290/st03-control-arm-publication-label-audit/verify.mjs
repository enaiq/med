import {readFileSync} from "node:fs";

function verify(e) {
  const {review,final,cited_conference,positive_control}=e.published_roles;
  const total=final.control_n+final.other_arm_n;
  const result={
    printed_control:{review_table:review.control_label,primary_article:final.control_label,beijing_control:positive_control.control_label},
    labels_equal:review.control_label===final.control_label,
    source_alignment:{review_total:review.n,trial_total:total,trial_printed_total:final.n,conference_register_matches:cited_conference.isrctn===e.identity.ISRCTN,beijing_arm_counts_match:positive_control.control_n===final.control_n&&positive_control.other_arm_n===final.other_arm_n},
    adult_min:e.identity.age_min
  };
  if(result.labels_equal||total!==review.n||total!==final.n||!result.source_alignment.conference_register_matches||!result.source_alignment.beijing_arm_counts_match||e.identity.age_min<18) throw Error('alignment check failed');
  return result;
}

const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
