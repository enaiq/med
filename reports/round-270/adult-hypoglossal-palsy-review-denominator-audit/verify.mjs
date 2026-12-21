// 仅正式出版物的组级数字。node verify.mjs > results.json
const F=x=>Number(x.toFixed(9));
const inputs=[
 ["Tongue weakness",67,761],["Dysarthria",58,659],["Dysphagia",57,648],
 ["Headache",48,545],["Jaw or neck pain",36,522],["Hoarseness",28,318],
 ["Tongue swelling",10,114],["Tongue deviation",74,841],["Tongue atrophy",25,284],
 ["Soft palate deviation",23,261],["Horner syndrome",17,193]
];
const nPublished=87;
function possibleDenominators(count,targetTenths,maxN){
  const out=[];
  for(let n=count;n<=maxN;n++){
    if((2*targetTenths-1)*n<=2000*count&&2000*count<(2*targetTenths+1)*n)out.push(n);
  }
  return out;
}
const table2=inputs.map(([label,count,targetTenths])=>({
  label,count,printedPercent:targetTenths/10,
  possibleNWithinPrintedReview:possibleDenominators(count,targetTenths,nPublished),
  possibleNThrough88:possibleDenominators(count,targetTenths,nPublished+1),
  percentUsing87:F(100*count/nPublished),
  percentUsing88:F(100*count/(nPublished+1))
}));
const fittedBy88=table2.filter(x=>x.possibleNThrough88.includes(88)).length;
const matchedWithin87=table2.filter(x=>x.possibleNWithinPrintedReview.length).map(x=>[x.label,x.possibleNWithinPrintedReview]);
const goodRoleTable1={complete:35,almostComplete:22,good:57,otherOutcome:22,percentPrint:65.5};
const goodRoleTable5={complete:35,almostComplete:23,good:58,otherOutcome:22,nPrint:80,percentPrint:72.5};
const tableOutcome={
  goodRoleTable1,goodRoleTable5,
  table1SumOfOutcomeLabels:goodRoleTable1.good+goodRoleTable1.otherOutcome,
  table1GoodPercentAll87:F(100*goodRoleTable1.good/nPublished),
  table1GoodPercentTwoLabelSum:F(100*goodRoleTable1.good/(goodRoleTable1.good+goodRoleTable1.otherOutcome)),
  table5SumOfOutcomeLabels:goodRoleTable5.good+goodRoleTable5.otherOutcome,
  table5GoodPercentTableN:F(100*goodRoleTable5.good/goodRoleTable5.nPrint)
};
const reviewFrame={nPublished,studies:73,isolated:56,multiple:31};
const jaipur={n:12,observedAgeRange:[43,68],male:8,female:4};
if(fittedBy88!==10||matchedWithin87.length!==1||matchedWithin87[0][1].join()!=="69"||reviewFrame.isolated+reviewFrame.multiple!==nPublished||jaipur.male+jaipur.female!==jaipur.n||goodRoleTable1.complete+goodRoleTable1.almostComplete!==goodRoleTable1.good||goodRoleTable5.complete+goodRoleTable5.almostComplete!==goodRoleTable5.good) throw new Error("Published aggregates failed verification");
console.log(JSON.stringify({reviewFrame,table2,fittedBy88,matchedWithin87,tableOutcome,jaipur},null,2));
