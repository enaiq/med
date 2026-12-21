import {readFileSync} from 'node:fs';

function check(x) {
  const S=x.sources,A=S.conference,T=S.tga,C=S.csco,Z=S.zhejiang,P=S.paper,B=S.wcjd;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const assert=(t,label)=>{if(!t)throw Error(label)};
  assert(P.factorialRandomized===A.factorialRandomized&&A.factorialRandomized===1401&&S.age.minEligibleAge===18,"published randomization and adult criterion");
  assert(eq(A.onTreatment.monthsComparisonThenControl,T.onTreatmentMonthsComparisonThenControl)&&T.population==="intention-to-treat","regulatory ITT on-treatment comparison");
  assert(A.onTreatment.endWindowDaysAfterLastStudyTreatment===28&&eq(A.onTreatment.eventLabels,["progression","death"]),"author-defined event observation window");
  assert(C.medianMonths===A.onTreatment.monthsComparisonThenControl[0]&&eq(Z.medianMonthsComparisonThenControl,A.onTreatment.monthsComparisonThenControl)&&Z.hazardRatio===A.onTreatment.hazardRatio,"same effect estimates attached to printed participant wording");
  assert(eq(A.primary.monthsComparisonThenControl,P.primaryMonthsComparisonThenControl)&&eq(A.primary.monthsComparisonThenControl,B.primaryMonthsComparisonThenControl)&&eq(A.primary.monthsComparisonThenControl,C.primaryPfsMonthsComparisonThenControl)&&eq(A.primary.monthsComparisonThenControl,T.primaryMonthsComparisonThenControl)&&eq(A.primary.monthsComparisonThenControl,Z.primaryMonthsComparisonThenControl),"primary estimates positive controls");
  assert(P.primaryHazardRatio===A.primary.hazardRatio&&C.primaryP===A.primary.p&&B.targetDOI===x.study.paperDOI,"study identity and formal citation");
  return {packet:x.packet,primary:A.primary,windowSpecific:A.onTreatment,tableAnalysisPopulation:T.population,conferenceRandomized:A.factorialRandomized,adultMinimumAge:S.age.minEligibleAge,domesticRoleWording:[C.phrase,Z.phrase],formalDomesticCitation:B.citation};
}

const data=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(check(data),null,2)+'\n');
