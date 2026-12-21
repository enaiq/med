import { readFileSync } from 'node:fs';
function audit(e) {
  const p=e.published;
  // A symbolic publication-field example, not a participant or a clinical rule.
  const ratioPresent=false, copyExample=3;
  const printedCommonRatio = ratioPresent;
  const publishedAlternative = !ratioPresent && copyExample < p.copy_threshold_if_ratio_missing_exclusive;
  return { trial:e.case, published_ratio_limit_exclusive:p.ratio_threshold_exclusive,
    published_copy_limit_exclusive_when_ratio_missing:p.copy_threshold_if_ratio_missing_exclusive,
    record_label_candidates:p.domestic.map(d=>({source:d.source, actual_reference:d.ref,
      printed_total:d.total, aligns_on_total:d.total===p.randomized,
      has_room_for_the_published_alternative:!d.ratio_published_as_shared_condition})),
    symbolic_missing_ratio_example:{ ratio_present:ratioPresent, paper_alternative_satisfied:publishedAlternative,
      printed_common_numeric_condition_satisfied:printedCommonRatio },
    randomized_minus_sponsor_target:p.randomized-p.target,
    positive_control:p.positive
  };
}
const evidence = JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(audit(evidence),null,2)+'\n');
