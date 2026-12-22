const total = 23;
const alternateCategory = 2;
const zhAllStroke = 21;
const zhInfarction = 12;
const zhHemorrhage = 9;
const enIschemicStroke = 21;
const pct = (x,n) => Number((100*x/n).toFixed(6));
const result = {
  published: {total, alternateCategory, zhAllStroke, zhInfarction, zhHemorrhage, zhInfarctionPercent:57.1, zhHemorrhagePercent:42.9, enIschemicStroke},
  recomputed: {
    etiologyTotal: alternateCategory + zhAllStroke,
    strokeSubtypesTotal: zhInfarction + zhHemorrhage,
    zhInfarctionAmongAllStrokePercent: pct(zhInfarction, zhAllStroke),
    zhHemorrhageAmongAllStrokePercent: pct(zhHemorrhage, zhAllStroke),
    englishPrintedCountMinusChineseInfarctionCount: enIschemicStroke - zhInfarction,
    englishPrintedCountEqualsChineseAllStrokeCount: enIschemicStroke === zhAllStroke
  }
};
if (result.recomputed.etiologyTotal !== total || result.recomputed.strokeSubtypesTotal !== zhAllStroke || Number(result.recomputed.zhInfarctionAmongAllStrokePercent.toFixed(1)) !== result.published.zhInfarctionPercent || Number(result.recomputed.zhHemorrhageAmongAllStrokePercent.toFixed(1)) !== result.published.zhHemorrhagePercent) throw new Error("Aggregate cross-check failed");
console.log(JSON.stringify(result, null, 2));
