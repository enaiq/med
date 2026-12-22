"use strict";
function check(e) {
  const a=(cond,label)=>{if(!cond)throw new Error(label);};
  const s=e.sources;
  a(s.bjcancer2021.citedDoi===s.nejm.doi,"same cited formal paper");
  a(s.nejm.enrolled===s.conference.randomized &&
    s.nejm.enrolled===s.bjcancer2018.recruitmentReported &&
    s.nejm.enrolled===s.sjtu.rowN,"author, earlier report and table");
  a(s.bjcancer2021.analysisPrinted===s.nejm.primaryAnalysis,"principal analysis number retained");
  a(s.abcsg8.nctDescribed===e.mother.id && s.abcsg8.separateMother &&
    s.abcsg8.concludedRecruitmentReported===s.bjcancer2021.enrolledPrinted &&
    s.abcsg8.year<s.conference.yearOfMeeting,"prior recruitment record");
  const difference=s.bjcancer2021.enrolledPrinted-s.nejm.enrolled;
  a(difference===2,"difference of printed totals");
  a(s.sjtu.refs.join()==="26" && s.sjtu.actualReference.includes(s.conference.id),"table actual reference");
  a(s.sjtu.headingCategory!==s.sjtu.rowCategory && s.conference.priorTamoxifenCategory.n>0 && s.conference.companionCategory.includes("AI"),"caption range");
  return {trial:e.mother.id,priorRecruitment:s.abcsg8.concludedRecruitmentReported,difference2021:difference,mainAnalysis:s.nejm.primaryAnalysis,earlyTamoxifenCategory:s.conference.priorTamoxifenCategory};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
  const fs=require("node:fs"), path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
