"use strict";
function check(data) {
  const {facts,mothers}=data;
  const x=facts.pharmacy.issue_item, y=facts.pharmacy.same_article_control;
  const hovon=mothers.HOVON, upfront=mothers.UPFRONT;
  const equal=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const result={
    print_ref11_points_to_other_registered_mother:x.inline_reference===11 &&
      x.named===hovon.acronym && x.citation_mother===upfront.acronym &&
      hovon.registration!==upfront.registration,
    same_article_ref5_matches_named_mother:y.inline_reference===5 &&
      y.named===hovon.acronym && y.citation_mother===y.named,
    same_named_arm_pair_in_news_and_original:equal(facts.med.arms,facts.author_primary.arms) &&
      hovon.acronym.startsWith(facts.med.named+"/"),
    registration_and_authors_agree_on_phase:facts.registered.phase===hovon.phase &&
      facts.author_primary.phase===hovon.phase && facts.early_author_conference_index.phase===hovon.phase,
    news_phase_differs:facts.med.phase!==hovon.phase,
    independent_group_count_roles:hovon.arms===2 && hovon.randomized_eligible_n===facts.author_primary.randomized_eligible_n &&
      upfront.arms===3 && upfront.randomized_n===502
  };
  if (Object.values(result).some(x=>!x)) throw new Error(JSON.stringify(result));
  return result;
}
if (typeof require!=="undefined" && typeof module!=="undefined" && require.main===module) {
  const fs=require("node:fs"), path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
