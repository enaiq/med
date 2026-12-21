"use strict";
const fs=require("node:fs");
const path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const d=I.domestic_table,o=I.public_original_abstracts,k=I.karger_table;
const ref=Object.fromEntries(d.actual_references.map(x=>[x.label,x]));
const spanishFields=Object.keys(d.spanish_table_coefficients).map(x=>({
 field:x,chinaTable:d.spanish_table_coefficients[x],spanishOriginal:o.spanish[x],same:d.spanish_table_coefficients[x]===o.spanish[x]
}));
const round2=x=>Math.round(x*100)/100;
const chineseFields=Object.keys(d.chinese_table_coefficients).map(x=>({
 field:x,chinaTable:d.chinese_table_coefficients[x],shanghaiOriginal:o.chinese[x],originalRounded2:round2(o.chinese[x]),
 same:d.chinese_table_coefficients[x]===round2(o.chinese[x])}));
const named=[...new Set([...k.factor_1_named_domains,...k.factor_2_named_domains])];
const results={
 domesticSpanish:{spanishRosaPrintedCitation:d.reference_labels.spanish_rosa,actualMarkedWork:ref[d.reference_labels.spanish_rosa],
   adjacentReferenceStrength:ref[13],drSupermanPrintedCitation:d.reference_labels.dr_superman,spanishFields},
 domesticChinese:{markedWork:ref[d.reference_labels.chinese_rosa],chineseFields},
 karger:{reportedDomains:k.reported_domains, namedDomains:named, namedDomainCount:named.length,
   reportedFactors:k.reported_factors,reportedItems:k.reported_items, originalAbstractFactorCount:o.chinese.factor_count, originalAbstractPatients:o.chinese.number_patients_with_ad, listedN:k.reported_n}
};
const tests={spanishStatsMatchAdjacentReference:spanishFields.every(x=>x.same)&&ref[13].tool==="Spanish ROSA",
 bothRowsShow14:d.reference_labels.spanish_rosa===14&&d.reference_labels.dr_superman===14&&ref[14].tool==="Dr. SUPERMAN",
 chineseStatsMatchAfterRounding:chineseFields.every(x=>x.same),
 domainCountAddUp:named.length===4&&k.reported_domains===3,
 kargerAndOriginalIdentityAndTwoFactors:k.actual_reference_doi===ref[7].doi &&k.reported_factors===o.chinese.factor_count&&k.reported_n===o.chinese.number_patients_with_ad};
if(!Object.values(tests).every(Boolean))throw new Error(JSON.stringify(tests));
console.log(JSON.stringify({...results,tests},null,2));
