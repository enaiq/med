// node verify.mjs > results.json
// Published aggregate text and one caption; no rows about individual cases.
const india={titleSeries:7,enrollment:7,ageAtAssessment:[23,45],sexCounts:[4,3],sideCounts:[4,3],table1Caption:8};
const japan={abstractStudies:57,resultsArticlesIncludingThisReport:56,languageCounts:{English:46,Japanese:2,French:2,Russian:2,German:1,Spanish:1,Chinese:1,Korean:1,Latin:1},totalPatientsPublished:117};
const sum=x=>x.reduce((a,b)=>a+b,0);
const total=sum(Object.values(japan.languageCounts));
const x={
  adult_india_group:{...india,checks:{sexTotal:sum(india.sexCounts),sideTotal:sum(india.sideCounts),captionMinusEnrollment:india.table1Caption-india.enrollment}},
  japanese_review_publication_unit:{...japan,languageCountSum:total,languageSumMinusResults:total-japan.resultsArticlesIncludingThisReport,languageSumEqualsAbstract:total===japan.abstractStudies}
};
if(india.titleSeries!==india.enrollment||x.adult_india_group.checks.sexTotal!==india.enrollment||x.adult_india_group.checks.sideTotal!==india.enrollment||x.adult_india_group.checks.captionMinusEnrollment!==1||total!==57||x.japanese_review_publication_unit.languageSumMinusResults!==1)throw Error("Published counts changed");
console.log(JSON.stringify(x,null,2));
