// Published aggregate accounting only. No external fetches or person rows.
const N=29, lost=7, sixComplete=19;
const p=(x,n)=>Number((100*x/n).toFixed(8));
const sums=(a)=>a.reduce((x,y)=>x+y,0);
const displayed=(x,n,d)=>Number((100*x/n).toFixed(d));
const enumerated=Array.from({length:N+1},(_,i)=>i).filter(i=>displayed(i,N,1)===82.8);
const table4=[16,11,1];
const out={
 sixMonths:{enrolled:N,observed:N-lost,lost,completeCount:sixComplete,percentPerEnrolled:p(sixComplete,N),percentPerObserved:p(sixComplete,N-lost),countsForTextPercent82point8WithFixed29:enumerated,tableCounts:[19,2,1,7],completeAmongEnrolledIfMissingStatusAllUnknown:[p(sixComplete,N),p(sixComplete+lost,N)]},
 threeMonthTable:{counts:[21,5,3],n:sums([21,5,3])},
 visualAcuity:{printedRowCounts:table4,printedCountSum:sums(table4),printedTotal:N,printedRowPercent:[48.3,37.9,10.3],basedOnTableTotalPercent:table4.map(v=>p(v,N))},
 sexes:{count:[15,14],percent:[p(15,N),p(14,N)]},
 agesPrinted:[{location:"abstract",minimum:19,maximum:85,mean:48.17},{location:"results",minimum:19,maximum:80,mean:48.17}],
 tzuChiPositiveControl:[p(23,40),p(8,40)]
};
if(enumerated.length!==1||enumerated[0]!==24||sums(out.sixMonths.tableCounts)!==N||out.threeMonthTable.n!==N)throw Error("unexpected aggregate result");
console.log(JSON.stringify(out,null,2));
