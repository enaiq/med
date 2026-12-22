"use strict";
function check(e) {
 const g=e.sources.chinese_guideline, en=e.sources.authorized_translation, t=e.sources.source_trial;
 const to1=(n,d)=>Math.round(1000*n/d)/10;
 const composition=to1(t.history_category,t.measurable);
 const within=to1(t.outcome_in_history_category,t.history_category);
 if (!(t.outcome_in_history_category < t.history_category &&
       t.history_category < t.measurable && t.measurable < t.brain_metastasis_at_baseline &&
       t.brain_metastasis_at_baseline < t.treated) ||
       g.printed_reference !== 146 || en.printed_reference !== 145 ||
       g.printed_role !== en.printed_role || t.publication_role === g.printed_role ||
       within !== t.publication_pct || within !== g.printed_pct || within !== en.printed_pct ||
       composition === within) throw new Error("刊载分母对照失败");
 return {population:[t.treated,t.brain_metastasis_at_baseline,t.measurable],
         history:[t.history_category,t.measurable,composition],
         within_history:[t.outcome_in_history_category,t.history_category,within],
         citation_numbers:[g.printed_reference,en.printed_reference]};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module){
 const fs=require("node:fs"),path=require("node:path");
 console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
