"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const m=x.main;
const inside=(i,n,q)=>{
 const left=2n*BigInt(i)*1000n;
 return BigInt(2*q-1)*BigInt(n)<=left && left<BigInt(2*q+1)*BigInt(n);
};
const compatible=(n,q)=>Array.from({length:n+1},(_,i)=>i).filter(i=>inside(i,n,q));
const summarize=(n,p)=>({printed_percent:p/10,n,compatible_counts:compatible(n,p)});
const lower=2000*m.printedChinesePatientCount/(2*m.pctTenths+1);
const upper=2000*m.printedChinesePatientCount/(2*m.pctTenths-1);
const nearestAnyN=Array.from({length:Math.max(0,Math.floor(upper)-Math.floor(lower))},(_,i)=>i+Math.floor(lower)+1).filter(n=>inside(m.printedChinesePatientCount,n,m.pctTenths));
const truncCompatible=(i,n,q)=>BigInt(q)*BigInt(n)<=BigInt(i)*1000n && BigInt(i)*1000n<BigInt(q+1)*BigInt(n);
const target=summarize(m.eligibleSurveyNChinese,m.pctTenths);
const controls=x.comparisonOccurrenceRateTenths.map(q=>summarize(m.eligibleSurveyNChinese,q));
if(m.eligibleSurveyNChinese!==m.eligibleSurveyNEnglish || m.printedChinesePatientCount<=m.eligibleSurveyNChinese || nearestAnyN.length || target.compatible_counts.join()!=="337" || controls.map(z=>z.compatible_counts.join()).join()!=="278,175,147,148,143" || !truncCompatible(357,360,991))throw Error("Published observations or scope control failed");
console.log(JSON.stringify({
 china_abstract:{printed_n_both:m.eligibleSurveyNChinese,printed_chinese_count:m.printedChinesePatientCount,printed_rate_percent:m.pctTenths/10,printed_count_excess:m.printedChinesePatientCount-m.eligibleSurveyNChinese,raw_percent_from_printed_n_and_chinese_count:100*m.printedChinesePatientCount/m.eligibleSurveyNChinese,nearest_with_fixed_printed_n:target,rate_percent_for_compatible_count:100*target.compatible_counts[0]/m.eligibleSurveyNChinese,printed_count_minus_compatible_count:m.printedChinesePatientCount-target.compatible_counts[0],nearest_with_fixed_printed_count:{lowest_real_denominator_exclusive:lower,highest_real_denominator_inclusive:upper,compatible_positive_integer_denominators:nearestAnyN},truncation_sensitivity:{example_compatible_different_denominator:360,exact_percent:100*m.printedChinesePatientCount/360,printed_percent:Number(BigInt(m.printedChinesePatientCount)*1000n/360n)/10}},
 comparison_occurrence_percentages:controls, scope:"ordinary equal-weight counts, half-up one-decimal percentage unless stated otherwise"
},null,2));
