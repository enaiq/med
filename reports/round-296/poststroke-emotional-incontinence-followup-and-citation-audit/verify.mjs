const published = {
  "kwon": {
    "minAge": 20,
    "centersPreviouslyEnrolledN": 356,
    "followupN": 222,
    "baselinePseiN": 19,
    "printedBaselinePercent": 8.6,
    "abstractMedianMonths": 59.5,
    "abstractIqrMonths": [
      50,
      70
    ],
    "resultsWholeRangeMonths": [
      35,
      83
    ],
    "resultsParentheticCenterMonths": 60,
    "resultsParentheticRangeMonths": [
      50,
      70
    ]
  },
  "citedInApa": {
    "totalN": 122,
    "hemorrhageN": 22,
    "pseiN": 50,
    "printedPercent": 34
  },
  "kimAuthorAbstract": {
    "totalN": 148,
    "infarctN": 126,
    "hemorrhageN": 22,
    "pseiN": 50,
    "printedPercent": 34
  },
  "hongKong": {
    "screenedN": 516,
    "pseiN": 39,
    "printedPercent": 7.6,
    "matchedControlsN": 39
  }
};
const {kwon:k,citedInApa:a,kimAuthorAbstract:n,hongKong:h}=published;
const pct=(x,y)=>Number((100*x/y).toFixed(8));
const r={
  exactSameInnerEndpoints:JSON.stringify(k.abstractIqrMonths)===JSON.stringify(k.resultsParentheticRangeMonths),
  fullRangeEnclosesInnerEndpoints:k.resultsWholeRangeMonths[0]<k.abstractIqrMonths[0]&&k.resultsWholeRangeMonths[1]>k.abstractIqrMonths[1],
  roundedAbstractMedian:Math.round(k.abstractMedianMonths),
  adultFollowupBaselineShare:pct(k.baselinePseiN,k.followupN),
  originalStrokeTypesTogether:n.infarctN+n.hemorrhageN,
  pctUsingQuotedDenominator:pct(a.pseiN,a.totalN),
  pctUsingAuthorDenominator:pct(n.pseiN,n.totalN),
  hongKongPrintedCountShare:pct(h.pseiN,h.screenedN)
};
if (!r.exactSameInnerEndpoints || r.roundedAbstractMedian!==k.resultsParentheticCenterMonths || r.originalStrokeTypesTogether!==n.totalN || Math.round(r.pctUsingAuthorDenominator)!==n.printedPercent || Number(r.hongKongPrintedCountShare.toFixed(1))!==h.printedPercent) throw new Error("Aggregate cross-check failed");
console.log(JSON.stringify({published,recomputed:r},null,2));
