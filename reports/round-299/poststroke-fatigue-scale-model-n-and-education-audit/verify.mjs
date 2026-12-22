const published = {
  "eligibilityAgeYears": [
    18,
    59
  ],
  "printedParticipantAgeRangeYears": [
    22,
    59
  ],
  "modeledN": {
    "abstractAndMethods": 218,
    "results": 180,
    "regressionComplete": 180
  },
  "declaredScoreValues": [
    1,
    7
  ],
  "table3": {
    "counts": [
      55,
      78,
      47
    ],
    "reportedGroupPercent": [
      30.6,
      43.3,
      26.1
    ],
    "groupMeansByTime": [
      [
        3.85,
        5.62,
        7.15
      ],
      [
        3.42,
        5.02,
        6.78
      ],
      [
        3.08,
        4.38,
        6.32
      ],
      [
        2.85,
        3.75,
        5.85
      ]
    ],
    "reportedPooledMeans": [
      5.48,
      4.99,
      4.49,
      4.02
    ]
  },
  "education": {
    "printedChiSq": 22.31,
    "printedP": "<0.001",
    "withinClassCounts": [
      [
        14,
        18,
        23
      ],
      [
        28,
        26,
        24
      ],
      [
        20,
        14,
        13
      ]
    ],
    "table1CategoryCounts": [
      62,
      58,
      60
    ]
  }
};
const f=published.table3, e=published.education;
const sum=a=>a.reduce((s,x)=>s+x,0);
const N=sum(f.counts);
const r=e.withinClassCounts.map(sum);
const c=e.withinClassCounts[0].map((_,i)=>sum(e.withinClassCounts.map(y=>y[i])));
const df=(r.length-1)*(c.length-1);
const chi=e.withinClassCounts.reduce((a,row,i)=>a+row.reduce((b,x,j)=>{
const expected=r[i]*c[j]/N;return b+(x-expected)**2/expected;},0),0);
const sf4=x=>Math.exp(-x/2)*(1+x/2);
const fixed=x=>Number(x.toFixed(10));
const results={
  upperOfDeclaredScoreScale:published.declaredScoreValues[1],
  lowerOfPrintedHighClassT1:fixed(f.groupMeansByTime[0][2]-.005),
  printedFitNDiscrepancy:published.modeledN.abstractAndMethods-published.modeledN.results,
  countsTotal:N,
  groupPct:f.counts.map(x=>fixed(100*x/N)),
  conditionalPooledMeans:f.groupMeansByTime.map(row=>fixed(sum(row.map((x,i)=>x*f.counts[i]))/N)),
  education:{rowTotals:r,columnTotals:c,df,pearsonChiSq:fixed(chi),p:fixed(sf4(chi)),nominalPUsingPrintedChiSq:fixed(sf4(e.printedChiSq))}
};
if(df!==4 || r.some((x,i)=>x!==f.counts[i]) || c.some((x,i)=>x!==e.table1CategoryCounts[i]) || results.conditionalPooledMeans.some((x,i)=>Number(x.toFixed(2))!==f.reportedPooledMeans[i]))throw new Error("Aggregate cross-check failed");
console.log(JSON.stringify({published,recomputed:results},null,2));
