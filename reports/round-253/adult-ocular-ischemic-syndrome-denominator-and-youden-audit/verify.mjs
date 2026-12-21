// Only the public numbers of the two articles enter the calculation.
const pct=(k,n)=>100*k/n;
const roundPct=(k,n,dec)=>Math.floor((2*k*100*10**dec+n)/(2*n));
const byNum=(target,n,dec)=>Array.from({length:n+1},(_,k)=>k).filter(k=>roundPct(k,n,dec)===target);
const byDen=(target,k,max,dec)=>Array.from({length:max-k+1},(_,i)=>i+k).filter(n=>roundPct(k,n,dec)===target);
const Y={studyPeople:20,studyEyes:24,bilateralPeople:4,visualAcuityCounts:[4,9,8,3],visionLossEyes:13,transientLossEyes:13,transientLossPrintedPct:58.33};
const H={oisPeople:120,acutePeople:57,chronicPeople:63,reportedAcuteLabels:[32,20,5],discussionTwoLabelsPct:47.5,YoudenMaximumPrinted:.44,sensitivityPct:81.3,specificityPct:67.8};
const p=(x,d=8)=>Number(x.toFixed(d));
const J=(sensPct,specPct)=>(sensPct+specPct)/100-1;
const sum=a=>a.reduce((x,y)=>x+y,0);
const [a,b]=H.reportedAcuteLabels;
const vals={
  yang:{
    published:Y, transientLossPercentOn24:p(pct(Y.transientLossEyes,Y.studyEyes)),
    possibleWholeEyeDenominatorsFor13At58_33:byDen(5833,13,24,2),
    possibleWholeEyeNumeratorsOn24At58_33:byNum(5833,24,2),
    caseAndEyeLedger:Y.studyPeople+Y.bilateralPeople,
    visualAcuitySum:sum(Y.visualAcuityCounts), visualAcuityEachPct:Y.visualAcuityCounts.map(k=>p(pct(k,Y.studyEyes))),
    visionLossPercentAsControl:p(pct(Y.visionLossEyes,Y.studyEyes))
  },
  hou:{
    published:H, JForPrintedWorkingPoint:p(J(H.sensitivityPct,H.specificityPct)),
    JRoundingBoundsWithOneDecimalPctEach:[p(J(H.sensitivityPct-.05,H.specificityPct-.05)),p(J(H.sensitivityPct+.05,H.specificityPct+.05))],
    JRoundingBoundsForTwoDecimalsMaximum:[p(H.YoudenMaximumPrinted-.005),p(H.YoudenMaximumPrinted+.005)],
    twoLabelsUnionBoundsIfSamePublishedGroups:[Math.max(a,b),a+b],
    twoLabelsUnionPctBoundsIfSamePublishedGroups:[p(pct(Math.max(a,b),H.oisPeople)),p(pct(a+b,H.oisPeople))],
    twoLabelsIntersectionUpperIfSamePublishedGroups:Math.min(a,b),
    threePrintedAcuteLabelsSum:sum(H.reportedAcuteLabels),
    fractionOfAcuteAmongOIS:p(pct(H.acutePeople,H.oisPeople)),
    acuteAndChronicSum:H.acutePeople+H.chronicPeople,
    numeratorOn120At47_5:byNum(475,120,1)
  }
};
if(vals.yang.possibleWholeEyeDenominatorsFor13At58_33.length!==0 ||
  vals.yang.possibleWholeEyeNumeratorsOn24At58_33.join()!=="14" ||
  vals.hou.JRoundingBoundsWithOneDecimalPctEach[0] <= vals.hou.JRoundingBoundsForTwoDecimalsMaximum[1] ||
  vals.hou.numeratorOn120At47_5.join()!=="57" || vals.hou.threePrintedAcuteLabelsSum!==57) throw Error("arithmetic check");
console.log(JSON.stringify(vals,null,2));
