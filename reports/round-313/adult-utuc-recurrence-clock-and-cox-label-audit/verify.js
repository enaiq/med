"use strict";
const source = "10.3389/fonc.2022.1012292", reference = "10.1007/s00345-016-1835-1", total = 401;
const rows = [
 ["local recurrence",130,"32.4%"],
 ["lymphatic spread and/or distant metastasis",100,"24.9%"],
 ["UTUC death",91,"22.7%"],
 ["all-cause death",115,"28.7%"]
].map(([label,count,printed])=>({label,count,total,printed,
 replay:(Math.floor((2000*count+total)/(2*total))/10).toFixed(1)+"%"}));
const table2 = [
 {endpoint:"OS",HR:"2.82",CI:["1.23","6.43"],P:"0.014",associatedInSentence:false},
 {endpoint:"CSS",HR:"2.21",CI:["0.81","6.04"],P:"0.122",associatedInSentence:false},
 {endpoint:"RFS",HR:"2.63",CI:["1.22","5.64"],P:"0.013",associatedInSentence:true},
 {endpoint:"MFS",HR:"3.11",CI:["1.36","7.13"],P:"0.007",associatedInSentence:true}
].map(r=>({...r,belowPublishedThreshold:Number(r.P)<0.05,
 disagreesWithSentence:r.associatedInSentence !== (Number(r.P)<0.05)}));
const referenceRoles={source:reference,referenceNumber:17,harbinTextMonth:30,
 citedStudyMedianFollowupMonths:30,citedStudyFollowupIQRMonths:[15,57],
 citedRecurrence:{observedCount:171,reportedPercent:"25.4%"},
 citedUTUCDeath:{observedCount:150,reportedPercent:"21.9%"}};
if (!rows.every(r=>r.printed===r.replay)||table2.filter(r=>r.disagreesWithSentence).map(r=>r.endpoint).join()!=="OS") throw Error("group-level replay");
console.log(JSON.stringify({source,total,rows,univariableTumorNecrosisTable2:table2,referenceRoles},null,2));
