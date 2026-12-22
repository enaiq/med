import { readFileSync } from "node:fs";

function verify(e) {
  const {guide,original,secondary,control}=e.sources;
  const decode=s=>{
    const m=/^(\d+)([a-z]\d+)\/([a-z]\d+)$/.exec(s);
    if(!m) throw Error('unrecognized printed shorthand');
    return [m[1]+m[2],m[1]+m[3]];
  };
  const print=s=>({literal:s.label,tokens:decode(s.label)});
  const sum=e.identity.randomized_arms.reduce((a,n)=>a+n,0);
  const result={fixed_entries:e.fixed_review.complete_entries,matched_reference:guide.cited_doi===original.doi && original.doi===e.identity.doi,
    labels:{guide:print(guide),original:print(original),published_author_secondary:print(secondary),china_notice_control:print(control)},
    identical_printed_codes:decode(guide.label).filter(v=>decode(original.label).includes(v)),
    author_definition_and_controls_agree:original.label===secondary.label && original.label===control.label,
    randomized_sum:sum,randomized_printed:e.identity.randomized_reported};
  if(!result.matched_reference||!result.author_definition_and_controls_agree||result.identical_printed_codes.length!==0||sum!==result.randomized_printed||e.identity.eligible_adult_years[0]<18) throw Error('document or label reconciliation failed');
  return result;
}

const data=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
process.stdout.write(JSON.stringify(verify(data),null,2)+"\n");
