// All inputs are printed aggregate statistics. No source or personal rows are downloaded.
const n=[50,65], a=[66,65.6], on=[62.1,61.4];
const r=(x,k=10)=>Number(x.toFixed(k));
const combine=(v)=>(v[0]*n[0]+v[1]*n[1])/(n[0]+n[1]);
const ageLimits=[combine([a[0]-.5,a[1]-.05]),combine([a[0]+.5,a[1]+.05])];
const upperAge=a[0]+.5;
const canDisplay50=Array.from({length:n[1]+1},(_,i)=>i).filter(i=>Math.round(100*i/n[1])===50);
function erfc(z){
  let term=z, sum=z;
  for(let k=1;k<90;k++){term*=-(z*z)/k; sum+=term/(2*k+1);}
  return 1-2*sum/Math.sqrt(Math.PI);
}
function pearson(a,b,c,d){
  const df1=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
  return {chi2:r(df1),p:r(erfc(Math.sqrt(df1/2)))};
}
const audit={
 timeframeAges:{presentationFromGroups:r(combine(a)),fullWeightsRangeWithRounding:ageLimits.map(x=>r(x)),anyPositiveWeightsUpper:upperAge, combinedPrinted:66.7, combinedLower:66.65, onsetFromGroups:r(combine(on))},
 briefUnresponsiveness:{time2PrintedTextPercentage:r(100*33/65),adjacentBelowPercentage:r(100*32/65),countsGiving50UnderNearestInteger:canDisplay50,pooledIfOtherGroup12:r(100*(12+33)/115)},
 positiveControls:{wakingTime2Percent:r(100*61/65),wakingInput:[37,13,61,4],wakingPearson:pearson(37,13,61,4),pooledSex:[34+51,16+14]}
};
if(!(upperAge<66.65&&canDisplay50.length===0&&Math.round(combine(on)*10)===617))throw new Error("aggregate checks");
console.log(JSON.stringify(audit,null,2));
