"use strict";
const fs=require("node:fs"),path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const a=I.stroke_original_public_abstract,h=I.hong_kong_conference_abstract,c=I.carlew_review;
const complete=g=>g.n===g.normal+g.impaired;
const groupsEqual=(g,j)=>["n","normal","impaired"].every(k=>g[k]===j[k]);
const O={
 group_count_checks:{stroke_public_abstract:complete(a.groups),hong_kong_conference:complete(h.groups),carlew_review:complete(c.reported_groups)},
 same_study_citation_numeric_fields:{
  same_group_n_across_three_publications:groupsEqual(a.groups,h.groups)&&groupsEqual(h.groups,c.reported_groups),
  conference_and_review_score_correlation:[h.score_correlation,c.score_correlation],
  conference_and_review_telephone_auc:[h.telephone_auc,c.telephone_auc]
 },
 timing_as_placed_by_publication:{
  clinic_to_telephone_stroke_public_abstract_months_described:a.published_interval_months_described,
  clinic_to_telephone_hong_kong_conference_months_described:h.assessment_interval_months_described,
  review_later_contact_parenthetical_months:c.months_parenthetical,
  review_parenthetical_text_attachment:c.attached_to_text
 }
};
if(!Object.values(O.group_count_checks).every(Boolean)||!O.same_study_citation_numeric_fields.same_group_n_across_three_publications||h.score_correlation!==c.score_correlation||h.telephone_auc!==c.telephone_auc||a.published_interval_months_described!==h.assessment_interval_months_described||c.months_parenthetical!==39.4)throw Error("citation checks");
console.log(JSON.stringify(O,null,2));
