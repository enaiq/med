const {published} = {
  "published": {
    "adultStroke": {
      "n": 199,
      "minAge": 18,
      "maxAge": 85,
      "anyRls": 22,
      "beforeStroke": 10,
      "newAfterStroke": 12,
      "comorbidPercent": 11.1
    },
    "ferritin": {
      "chineseAbstract": {
        "beta": -133.3,
        "lower": -200.4,
        "upper": -70.1
      },
      "chineseResults": {
        "beta": -133.3,
        "lower": -200.4,
        "upper": -70.1
      },
      "table1": {
        "beta": -133.3,
        "lower": -200.4,
        "upper": -70.1
      },
      "englishAbstract": {
        "beta": -133.3,
        "lower": -200.4,
        "upper": -0.1
      }
    },
    "primaryRlsControls": {
      "methodsN": 11,
      "table3N": 12,
      "table3Women": 8,
      "table3WomenPercent": 66.7
    }
  }
};
const s = published.adultStroke, f=published.ferritin, c=published.primaryRlsControls;
const pct = (k,n) => Number((100*k/n).toFixed(6));
const recomputed = {
  englishMinusChineseUpper: Number((f.englishAbstract.upper-f.chineseAbstract.upper).toFixed(1)),
  allPrintedPointsAndLowerBoundsMatch: Object.values(f).every(x=>x.beta===f.chineseAbstract.beta&&x.lower===f.chineseAbstract.lower),
  primaryControlTableMinusMethodsN: c.table3N-c.methodsN,
  primaryControlWithTableNPercent: pct(c.table3Women,c.table3N),
  primaryControlWithMethodsNPercent: pct(c.table3Women,c.methodsN),
  rlsTimingSubsetsCombined: s.beforeStroke+s.newAfterStroke,
  anyRlsShareOfStrokeGroup: pct(s.anyRls,s.n)
};
if (!recomputed.allPrintedPointsAndLowerBoundsMatch || recomputed.rlsTimingSubsetsCombined!==s.anyRls || Number(recomputed.anyRlsShareOfStrokeGroup.toFixed(1))!==s.comorbidPercent || Number(recomputed.primaryControlWithTableNPercent.toFixed(1))!==c.table3WomenPercent) throw new Error("Published aggregate cross-check failed");
console.log(JSON.stringify({published,recomputed},null,2));
