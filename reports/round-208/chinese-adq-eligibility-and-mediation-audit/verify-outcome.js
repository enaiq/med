"use strict";
// Li et al., DOI 10.2147/JMDH.S443189, Tables 1 and 3.
// Entries are [participants, mean score, sample SD].
const groups = [[87, 12.54, 2.84], [120, 13.01, 2.98], [106, 15.10, 3.19]];
const n = groups.reduce((s, [k]) => s + k, 0);
const mean = groups.reduce((s, [k, m]) => s + k*m, 0)/n;
const within = groups.reduce((s, [k, , d]) => s + (k-1)*d*d, 0);
const between = groups.reduce((s, [k, m]) => s + k*(m-mean)**2, 0);
const sd = Math.sqrt((within+between)/(n-1));
const lowerWithin = groups.reduce((s, [k, , d]) => s + (k-1)*(d-0.005)**2, 0);
console.log(JSON.stringify({
  n, mean, sd, meanRoundingBounds: [mean-0.005, mean+0.005],
  conservativeSdLowerBound: Math.sqrt(lowerWithin/(n-1)),
  matchesTable2AtTwoDecimals: mean.toFixed(2)==="13.59" && sd.toFixed(2)==="3.20"
}, null, 2));
