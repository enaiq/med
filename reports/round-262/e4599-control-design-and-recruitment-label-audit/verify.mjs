import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
function derive(s){
  const a=s.trial,j=s.cnJournal,c=s.cnSignedArticle,g=s.cnGuideReview;
  const months=x=>{const [y,m]=x.split("-").map(Number);return 12*y+m-1;};
  const gap=(v,w)=>months(v)-months(w);
  const change=Math.round((a.osMonths[1]-a.osMonths[0])*10)/10;
  return {groupCheck:{armCounts:[a.controlN,a.studyN],addition:a.controlN+a.studyN,randomized:a.randomized,chinaJournalTableN:j.sameStudyTableNumber,signedArticleSameCounts:c.controlN===a.controlN&&c.studyN===a.studyN},controlLabels:{journal:j.control,author:a.control,regulatoryDesign:a.design},chronology:{originalStart:a.formalRecruitmentMonths[0],originalEnd:a.formalRecruitmentMonths[1],signedArticleStart:c.saidStartMonth,monthsAfterFormalEnd:gap(c.saidStartMonth,a.formalRecruitmentMonths[1]),monthsAfterFormalStart:gap(c.saidStartMonth,a.formalRecruitmentMonths[0])},taxaneTracking:{startSentence:c.taxaneInStartSentence,laterOnSamePage:c.taxaneLaterInSamePage,originalInBothRandomizedGroups:"紫杉醇"},positiveControls:{publishedOsMonths:a.osMonths,medianDifferenceMonths:change,chinaJournalMatchesDifference:change===j.reportedMedianOsDifferenceMonths,guideReviewMatches:g.osMonths.every((v,i)=>v===a.osMonths[i])&&g.osHr===a.osHr&&g.osP===a.osP}};
}
const src=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
const got=derive(src);
assert.deepEqual(got,expected);
assert.equal(got.groupCheck.addition,878);
assert.equal(got.chronology.monthsAfterFormalEnd,3);
assert.equal(got.chronology.monthsAfterFormalStart,36);
assert.equal(got.positiveControls.chinaJournalMatchesDifference,true);
assert.equal(got.positiveControls.guideReviewMatches,true);
console.log(JSON.stringify(got,null,2));
