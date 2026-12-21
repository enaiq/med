// Run with Node 18+ (no libraries, no network): node verify.mjs
function run(){
  const result=(x,n,d=1)=>Number((100*x/n).toFixed(d));
  const age=[31,68], n={AC_TH:35,TCH:26}, iv={AC_TH:0,TCH:0};
  const gradeThree={AC_TH:{discussion:3,table:2},TCH:{discussion:0,table:0}};
  const times={chinaDiscussionYears:3,citedAuthorAbstractYears:10.3};
  const p=(a,n)=>a.map(x=>result(x,n));
  const out={
    medicalPaperAgeRangeYears:age,
    printedArmDenominators:n,
    fullDomesticGroup:n.AC_TH+n.TCH,
    gradeThreeCounts:gradeThree,
    gradeFourTableCounts:iv,
    gradeThreeOrFourAC_THTable:gradeThree.AC_TH.table+iv.AC_TH,
    gradeThreeAC_THPercent:{discussion:result(3,35),table:result(2,35)},
    gradeThreePercentPointGap:Number((100*(3-2)/35).toFixed(6)),
    times,
    yearsDifference:Number((times.citedAuthorAbstractYears-times.chinaDiscussionYears).toFixed(1)),
    conservativeSameClockMinGapYears:Number(((10.3-.05)-(3+.5)).toFixed(2)),
    controlPrintedRoundedResponseRates:{AC_TH:p([32,11,9],35),TCH:p([21,13,10],26)}
  };
  if(out.fullDomesticGroup!==61||out.gradeThreeOrFourAC_THTable!==2||out.gradeThreeAC_THPercent.table!==5.7||out.gradeThreeAC_THPercent.discussion!==8.6||out.conservativeSameClockMinGapYears!==6.75||out.yearsDifference!==7.3||JSON.stringify(out.controlPrintedRoundedResponseRates)!==JSON.stringify({AC_TH:[91.4,31.4,25.7],TCH:[80.8,50,38.5]}))throw new Error("Published-field check failed");
  return out;
}
console.log(JSON.stringify(run(),null,2));
