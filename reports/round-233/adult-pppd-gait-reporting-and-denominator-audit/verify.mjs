"use strict";
// Only data in published cohort summaries and fixed formulas. Run: node verify.mjs
const n=45;
const round=(x,d)=>Number(x.toFixed(d));
function hitFraction(k,n,integerPrint,digits){
  const q=10**digits;
  return 2*q*k>=(2*integerPrint-1)*n&&2*q*k<(2*integerPrint+1)*n;
}
const roc = [
  ["步长",844,622,467],
  ["步速",533,711,244],
  ["站立相",844,644,489],
  ["双任务步长",578,711,289],
  ["双任务步速",711,711,422],
  ["双任务站立相",711,867,578],
  ["联合拟合",844,844,689]
].map(([label,sp,se,j])=>{
  const sc=[],tc=[],matching=[];
  for(let k=0;k<=n;k++){
    if(hitFraction(k,n,sp,3))sc.push(k);
    if(hitFraction(k,n,se,3))tc.push(k);
  }
  for(const tn of sc)for(const tp of tc){
    const num=tn+tp-n;
    if(hitFraction(num,n,j,3))matching.push({tn,tp,youden:round(num/n,12)});
  }
  if(matching.length!==1)throw new Error("ROC grid: "+label);
  return {label,printedSpSeJ:[sp/1000,se/1000,j/1000],...matching[0]};
});
// For ν=88 and t>0, P is I_x(44,1/2), x=ν/(ν+t²).
// Start I_x(1,1/2)=1-sqrt(1-x), apply the recurrence 43 times.
function studentTwoSided88(t){
  const x=88/(88+t*t),u=Math.sqrt(1-x);
  let s=1-u,term=.5*x*u;
  for(let a=1;a<44;a++){s-=term;term*=x*(a+.5)/(a+1)}
  return s;
}
const pControl=[2.52,3.20].map(t=>({
  printedT:t,df:88,p:round(studentTwoSided88(t),12),
  pWindowOverPrintedT:[round(studentTwoSided88(t+.005),12),round(studentTwoSided88(t-.005),12)]
}));
const intervalForMean100ths = (total,n,print)=>200*total>=(2*print-1)*n&&200*total<(2*print+1)*n;
const anyIntegerTotal45=Array.from({length:100*n+1},(_,k)=>k).filter(k=>intervalForMean100ths(k,n,5087));
const evenTotal45=anyIntegerTotal45.filter(x=>x%2===0);
const meanOnlyOtherDenominators=[];
for(let m=1;m<n;m++)for(let total=0;total<=100*m;total+=2)
  if(intervalForMean100ths(total,m,5087))meanOnlyOtherDenominators.push({m,total});
if(anyIntegerTotal45.join()!=="2289"||evenTotal45.length)throw new Error("DHI grid");
const denomExamples=[[33,229],[28,147],[129,292],[2006,9200]].map(([a,b])=>({a,b,percent:round(100*a/b,9)}));
const tableAuc=[.7895,.7905], textAuc=[.795,.805], intervalGap=round(textAuc[0]-tableAuc[1],6);
if(intervalGap<=0||pControl[0].p<.01||pControl[1].p>=.01||roc.length!==7)throw new Error("printed distinction");
console.log(JSON.stringify({
  caseGroupAgeYears:[18,65],groupSizesPrinted:[45,45],
  groupComparison:{paperTextBound:.01,tableSingleTaskBaseP:.014,tableDualTaskBaseP:.002,pControl},
  auc:{table:.790,text:.80,tableAuc,textAuc,intervalGap,tableCI:[.704,.885],textCI:[.70,.89]},
  dhi:{printedMean:50.87,meanWindow:[50.865,50.875],aggregateWindow:[2288.925,2289.375],anyIntegerTotal45,evenTotal45,
    nearestEvenTotalMeans:[round(2288/45,12),round(2290/45,12)],meanOnlyOtherDenominators},
  denominatorExamples:denomExamples,roc
},null,2));
