// Node.js, offline. All inputs are published group counts.
const source = {
  beijingPublishedClassifications: {
    columns: ["central", "peripheral", "undetermined"],
    rows: {pure: [8,0,6], predominantMixed: [8,0,0], otherMixed: [4,14,3]},
    reviewed: 53, analyzed: 43, ageRange: [12,78], printedCompositeP: "<0.001"
  },
  tianjin: {n: 38, ageRange: [18,68], sideTotals: [17,21], upwardBySide: [12,13],
    printedPercentSameFraction: [65.7,65.8]}
};
function choose(n,k) {
  if(k<0||k>n)return 0;
  k=Math.min(k,n-k);
  let r=1;
  for(let i=1;i<=k;i++)r=r*(n-i+1)/i;
  return r;
}
function chiTail1(x) {
  const a=Math.sqrt(x), b=12, steps=65536, h=(b-a)/steps, f=z=>Math.exp(-z*z/2);
  let s=f(a)+f(b);
  for(let i=1;i<steps;i++) s+=(i%2?4:2)*f(a+i*h);
  return Math.sqrt(2/Math.PI)*h*s/3;
}
function comparison(matrix) {
  const [[a,b],[c,d]]=matrix;
  const n=a+b+c+d, divisor=(a+b)*(c+d)*(a+c)*(b+d);
  const determinant=a*d-b*c;
  const pearson=n*determinant**2/divisor;
  const yates=n*Math.max(0,Math.abs(determinant)-n/2)**2/divisor;
  const weight=x=>choose(a+c,x)*choose(b+d,a+b-x);
  let atOrBelow=0;
  for(let x=0;x<=a+b;x++)if(weight(x)<=weight(a))atOrBelow+=weight(x);
  return {matrix, groupProportions:[a/(a+b),c/(c+d)], pearson, pearsonP:chiTail1(pearson),
    fisherProbabilityOrderedTwoSidedP:atOrBelow/choose(n,a+b), yates, yatesP:chiTail1(yates)};
}
const src=source.beijingPublishedClassifications.rows;
const totals=source.beijingPublishedClassifications.columns.map((_,i)=>src.pure[i]+src.predominantMixed[i]+src.otherMixed[i]);
function countMatrix(positive) {return totals.slice(0,2).map((v,i)=>[positive[i],v-positive[i]]);}
const t=source.tianjin;
const n=t.sideTotals.reduce((a,b)=>a+b,0), k=t.upwardBySide.reduce((a,b)=>a+b,0), percentage=100*k/n;
const out={source,
  beijing:{diseaseGroupTotals:totals, clinicalComparisonN:totals[0]+totals[1],
    narrow:comparison(countMatrix(src.predominantMixed)),
    composite:comparison(countMatrix(src.pure.map((x,i)=>x+src.predominantMixed[i])))},
  tianjin:{n,k,percentage,oneDecimalTruncation:Math.trunc(percentage*10)/10,
    oneDecimalNearest:Math.round(percentage*10)/10}
};
if(n!==38||k!==25||totals.join()!=="20,14,9"||!(out.beijing.narrow.pearsonP>0.001&&out.beijing.composite.pearsonP<0.001))throw Error("Group evidence check");
console.log(JSON.stringify(out,null,2));
