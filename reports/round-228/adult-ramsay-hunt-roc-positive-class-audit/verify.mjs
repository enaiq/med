// Offline reproduction of published arm totals and endpoint-role arithmetic.
const rnd=(v,d=8)=>Number(v.toFixed(d));
const arms={improved:85,notImproved:40}, n=arms.improved+arms.notImproved;
const matches=(k,d,p)=>Math.abs(2000*k-2*p*d)<=d; // p expressed in tenths of percentage points
const fracs=(p,d)=>Array.from({length:d+1},(_,i)=>i).filter(k=>matches(k,d,p));
const raw=[
 {model:'SII',printedSensitivity:700,printedSpecificity:894,printedAUC:.839},
 {model:'SII plus BMI',printedSensitivity:859,printedSpecificity:725,printedAUC:.840},
];
const rows=raw.map(x=>{
 const directions=Object.keys(arms).map(k=>{
   const other=k==='improved'?'notImproved':'improved', positive=arms[k], negative=arms[other];
   const p=fracs(x.printedSensitivity,positive),t=fracs(x.printedSpecificity,negative);
   return {label:k,positive,negative,truePositiveIntegers:p,trueNegativeIntegers:t};
 });
 const a=directions.filter(d=>d.truePositiveIntegers.length&&d.trueNegativeIntegers.length);
 if (a.length!==1||a[0].truePositiveIntegers.length!==1||a[0].trueNegativeIntegers.length!==1) throw Error('point grid');
 const q=a[0], tp=q.truePositiveIntegers[0], tn=q.trueNegativeIntegers[0];
 const nom=[tp,q.positive-tp,q.negative-tn,tn];  // TP, FN, FP, TN under that label
 const same=q.label==='improved'?nom:[nom[3],nom[2],nom[1],nom[0]];
 return {model:x.model,printedSensitivity:x.printedSensitivity/10,printedSpecificity:x.printedSpecificity/10,
   printedAUC:x.printedAUC,directions,compatiblePositiveLabel:q.label,matrixUnderCompatibleLabel:nom,
   positiveImprovementHarmonized:{matrix:same,sePct:rnd(100*same[0]/arms.improved),spPct:rnd(100*same[3]/arms.notImproved),
   correct:same[0]+same[3],accuracyPct:rnd(100*(same[0]+same[3])/n)}};
});
const result={n,arms,rows};
if(rows[0].compatiblePositiveLabel!=='notImproved'||rows[1].compatiblePositiveLabel!=='improved'||
   rows[0].positiveImprovementHarmonized.correct!==104||rows[1].positiveImprovementHarmonized.correct!==102) throw Error('aggregate check');
console.log(JSON.stringify(result,null,2));
