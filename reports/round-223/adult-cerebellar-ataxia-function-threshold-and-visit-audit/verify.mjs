// Public aggregate figures only; run locally: node verify.mjs
const table4={
 BBS:{m6:[".70","1.06","1.16"],m12:[".75",".27",".35"]},
 "SARA-bal":{m6:[".81",".86",".85"],m12:[".76",".36",".20"]},
 "MXE-LOS(R)":{m6:[".29",".41","1.39"],m12:[".54",".91",".91"]},
 SARA:{m6:[".86",".73","1.10"],m12:[".74",".37","1.50"]}
};
const abstract={
 BBS:[".75","1.06","1.16"],
 "SARA-bal":[".76",".86",".85"],
 "MXE-LOS(R)":[".29",".41","1.39"]
};
const nPos=12,nNeg=24,twicePairs=2*nPos*nNeg;
const thousandths=(rate)=>Math.round(1000*Number(rate));
// A binary equal-weight empirical AUC counts ties as 1/2; no rank reconstruction.
function candidates(rate){
 const m=thousandths(rate),hits=[];
 for(let k=0;k<=twicePairs;k++) if(1000*k>=(m-5)*twicePairs&&1000*k<(m+5)*twicePairs)hits.push(k);
 return hits;
}
const comparison=Object.entries(table4).map(([measure,rows])=>{
 const months=Object.entries(rows);
 const a=abstract[measure]||null;
 return {
  measure,
  printedAbstract:a,
  table4:rows,
  sameMonthTupleMatch:a?months.filter(([_,tuple])=>tuple.every((v,i)=>v===a[i])).map(([m])=>m):null,
  aucMatchMonth:a?months.filter(([_,tuple])=>tuple[0]===a[0]).map(([m])=>m):null,
  pairedSrmMatchMonth:a?months.filter(([_,tuple])=>tuple.slice(1).every((v,i)=>v===a[i+1])).map(([m])=>m):null,
  thresholdRows:months.map(([month,row])=>{
   const au=Number(row[0]),complement=1-au;
   return {month,publishedAuc:au,passesPrintedLE:au<=.70,passesReferenceGE:au>=.70,complementIfSameScoringOrderReversed:complement,doubleWinCandidates:candidates(row[0])};
  })
 };
});
const sum=(a)=>a.reduce((x,y)=>x+y,0);
const groups=[10,2,8,4,2,2,2,6];
const denominators={Table1Caption:40,sexCounts:[16,20],occupationCounts:[0,32,4],diagnosisCounts:groups,selectedNamedScaCounts:sum(groups.slice(0,5)),printedSca3:8,printedSca3PctAt36:800/36,scA3PctAt40:800/40,independentSums:[sum([16,20]),36,sum([0,32,4]),sum(groups)],table4Total:36,table4AnchorGroups:[24,12],articleObservedFollowUpByCount:[40,40-4,40-4-2],table4Month12StableImputedCount:2};
if(comparison[0].sameMonthTupleMatch.length!==0||comparison[1].sameMonthTupleMatch.length!==0||comparison[2].sameMonthTupleMatch.join("")!=="m6"||denominators.independentSums.some(n=>n!==36))throw Error("aggregate check");
console.log(JSON.stringify({comparison,denominators,month12SARAminusBBS:Number(table4.SARA.m12[0])-Number(table4.BBS.m12[0])},null,2));
