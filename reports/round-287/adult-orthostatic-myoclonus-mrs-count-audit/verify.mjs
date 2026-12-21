// node verify.mjs > results.json
// Group-level publication arithmetic only.
const printed = {cohort:42, ageAtStudy:[46,93], ageAtOnset:[45,89],
  table1:[{mRS:0,n:1,pct:2},{mRS:1,n:14,pct:33},{mRS:2,n:15,pct:36},{mRS:3,n:10,pct:24},{mRS:4,n:2,pct:5}],
  textThreshold:2,textCount:28,textDenominator:42,textIntegerPercent:67
};
const percent = n=>100*n/printed.cohort;
const tableSum = printed.table1.reduce((a,b)=>a+b.n,0);
const thresholdCount = printed.table1.filter(x=>x.mRS>=printed.textThreshold).reduce((a,b)=>a+b.n,0);
const o = {
  printed,
  table_counts_sum:tableSum,
  five_row_integer_percentages_reproduced:printed.table1.every(x=>Math.round(percent(x.n))===x.pct),
  table_threshold:{numerator:thresholdCount,denominator:tableSum,percent:+percent(thresholdCount).toFixed(8)},
  prose_threshold:{numerator:printed.textCount,denominator:printed.textDenominator,percent:+percent(printed.textCount).toFixed(8)},
  prose_minus_table_people:printed.textCount-thresholdCount,
  prose_minus_table_percentage_points:+(percent(printed.textCount)-percent(thresholdCount)).toFixed(8)
};
if(tableSum!==42||thresholdCount!==27||!o.five_row_integer_percentages_reproduced||o.prose_minus_table_people!==1||Math.round(percent(printed.textCount))!==printed.textIntegerPercent) throw Error("Published margins or reconciliation changed");
console.log(JSON.stringify(o,null,2));
