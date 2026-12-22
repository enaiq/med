// Published aggregate counts only. The wording and [28] are checked at the journal locations in sources.json.
const abstractCompleted = 220, methodsRecruited = 220, methodsIncluded = 198, resultsCompletedAndIncluded = 198;
const publishedSexMargins = [143, 55];
const publishedTableTotals = [198, 198, 198, 198]; // captions: Tables 1, 2, 3, 5
console.log(JSON.stringify({
  abstractCompleted,
  methodsRecruited,
  methodsIncluded,
  resultsCompletedAndIncluded,
  differenceAbstractVsResultsCompletion: abstractCompleted-resultsCompletedAndIncluded,
  ratioIncludedToRecruitedPct: 100*methodsIncluded/methodsRecruited,
  sumPublishedSexMargins: publishedSexMargins.reduce((a,b)=>a+b,0),
  publishedTableTotals
}, null, 2));
