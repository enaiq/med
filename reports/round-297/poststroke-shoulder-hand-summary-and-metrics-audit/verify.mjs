const published = {
  "shanghai": {
    "adultAgeLower": 18,
    "totalN": 36,
    "proseSex": {
      "male": 19,
      "female": 13
    },
    "proseAgeMean": 59.23,
    "table2": {
      "occurring": {
        "male": 12,
        "female": 7,
        "ageMean": 75.26
      },
      "nonOccurring": {
        "male": 11,
        "female": 6,
        "ageMean": 73.35
      }
    },
    "testCaption": {
      "accuracy": 0.875,
      "sensitivity": 0.8,
      "specificity": 0.5,
      "precision": 0.57142857
    },
    "separateOobAccuracyPercent": 72.73
  },
  "haimen": {
    "abstractShsN": 31,
    "abstractShsPercent": 34.1,
    "shsStrengthGrades": [
      14,
      13,
      43
    ],
    "nonShsStrengthGrades": [
      15,
      21,
      24
    ],
    "shsToneCategories": [
      13,
      3,
      4,
      11
    ]
  }
};
const sum=x=>x.reduce((a,b)=>a+b,0);
const d=(x,p=8)=>Number(x.toFixed(p));
const p=(x,n)=>d(100*x/n);
const a=published.shanghai, h=published.haimen;
const g=[a.table2.occurring,a.table2.nonOccurring],n=g.map(x=>x.male+x.female);
const bothTotal=sum(n), minGroupAge=Math.min(...g.map(x=>x.ageMean));
const exactUpper=Math.max(a.testCaption.sensitivity,a.testCaption.specificity);
const compareN=sum(h.nonShsStrengthGrades);
const r={
  proseSexTotal:a.proseSex.male+a.proseSex.female,
  tableSubgroupTotals:n,
  tableMale:sum(g.map(x=>x.male)),
  tableFemale:sum(g.map(x=>x.female)),
  tableSexTotal:bothTotal,
  conditionalCompleteAgeWeightedMean:d(sum(g.map((x,i)=>x.ageMean*n[i]))/bothTotal),
  minOfGroupAgeBoundsAtTwoDecimals:d(minGroupAge-0.005),
  maxOfProseAgeAtTwoDecimals:d(a.proseAgeMean+0.005),
  commonMatrixAccuracyRange:[Math.min(a.testCaption.sensitivity,a.testCaption.specificity),exactUpper],
  commonMatrixAccuracyUpperWithRounding:d(exactUpper+0.05),
  captionAccuracyLowerWithRounding:d(a.testCaption.accuracy-0.0005),
  haimenStrengthGradeTotal:sum(h.shsStrengthGrades),
  haimenToneCategoryTotal:sum(h.shsToneCategories),
  haimenComparisonGradeTotal:compareN,
  haimenConditionalPooledN:h.abstractShsN+compareN,
  haimenConditionalShsPercent:p(h.abstractShsN,h.abstractShsN+compareN)
};
if (r.tableSexTotal!==a.totalN || !(r.minOfGroupAgeBoundsAtTwoDecimals>r.maxOfProseAgeAtTwoDecimals) || !(r.commonMatrixAccuracyUpperWithRounding<r.captionAccuracyLowerWithRounding) || Number(r.haimenConditionalShsPercent.toFixed(1))!==h.abstractShsPercent) throw new Error("Aggregate cross-check failed");
console.log(JSON.stringify({published,recomputed:r},null,2));
