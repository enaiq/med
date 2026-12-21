// node verify.mjs > results.json
// Independently reproduce published aggregate arithmetic without patient-level data.
const rows=[
  {
    "period": "baseline",
    "numerator": 31,
    "denominator": 53,
    "printedPercent": 58.5
  },
  {
    "period": "follow_up_1",
    "numerator": 21,
    "denominator": 36,
    "printedPercent": 56.8
  },
  {
    "period": "follow_up_2",
    "numerator": 20,
    "denominator": 31,
    "printedPercent": 64.5
  },
  {
    "period": "follow_up_3",
    "numerator": 6,
    "denominator": 10,
    "printedPercent": 60
  }
];
const adult={
  "otEnrolled": 34,
  "controlEnrolled": 21,
  "otAgeRange": [
    54,
    87
  ],
  "controlAgeRange": [
    32,
    86
  ],
  "otWomenNumerator": 30,
  "otWomenDenominator": 34,
  "controlMenNumerator": 13,
  "controlMenDenominator": 20
};
const pct=(a,b)=>100*a/b;
const round=(n,d)=>Math.round(n*10**d)/10**d;
const f=rows[1];
const low=100*f.numerator/(f.printedPercent+.05), high=100*f.numerator/(f.printedPercent-.05);
const impliedDenominators=Array.from({length:Math.max(0,Math.floor(high)-Math.floor(low))},(_,i)=>Math.floor(low)+i+1);
const outcome={
  amsterdam_table_1:rows.map(row=>({...row,recomputedPercent:round(pct(row.numerator,row.denominator),8),rounded1:round(pct(row.numerator,row.denominator),1),agrees:round(pct(row.numerator,row.denominator),1)===row.printedPercent})),
  follow_up_1_same_numerator:{denominator_interval_open_closed_under_nearest_tenth:[round(low,8),round(high,8)],integer_compatible_denominators:impliedDenominators,illustration_21_over_37:round(pct(21,37),8)},
  independent_adult_abstract:{...adult,otWomenPercent:round(pct(adult.otWomenNumerator,adult.otWomenDenominator),8),controlMenPercent:pct(adult.controlMenNumerator,adult.controlMenDenominator)}
};
if(outcome.amsterdam_table_1.filter(row=>!row.agrees).length!==1||outcome.amsterdam_table_1[1].agrees||String(impliedDenominators)!=="37"||outcome.independent_adult_abstract.controlMenPercent!==65)throw Error("published arithmetic check changed");
console.log(JSON.stringify(outcome,null,2));
