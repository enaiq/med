"use strict";
function percent(count, total, digits) {
  const factor = Math.pow(10, digits);
  return (Math.floor((200 * factor * count + total) / (2 * total)) / factor).toFixed(digits) + "%";
}
const zhao = { doi:"10.13201/j.issn.1001-1420.2021.09.004", studyTotal:232, ageRange:[36,87], cssEndpoint:"death from UTUC" };
const seisen = { doi:"10.1016/j.eururo.2014.11.035", referenceNumber:17, reviewTotal:8275, endpoint:"intravesical recurrence", marginPooledHR:"1.90", marginP:"0.004" };
const rows = [
  { source:"Zhao", field:"positive margin", count:15, total:zhao.studyTotal, digits:1, recorded:"6.5%" },
  { source:"Zhao", field:"death from UTUC", count:38, total:zhao.studyTotal, digits:1, recorded:"16.4%" },
  { source:"Seisen", field:"intravesical recurrence in whole review", count:2402, total:seisen.reviewTotal, digits:0, recorded:"29%" }
].map(a=>({ ...a, recomputed:percent(a.count,a.total,a.digits) }));
if (!rows.every(a=>a.recorded===a.recomputed)) throw Error("aggregate margin/endpoint counts");
console.log(JSON.stringify({ zhao, seisen, positiveMarginInZhaoTable2:{ endpoint:"cancer-specific survival", univariable:["3.781","1.664","8.592","0.001"], multivariable:["2.737","1.030","7.278","0.044"] }, rows },null,2));
