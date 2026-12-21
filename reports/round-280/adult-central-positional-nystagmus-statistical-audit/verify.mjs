// Node.js. Offline group-level arithmetic. No source retrieval.
const counts={
  macdonald:{eligiblePeople:82,ageRange:[20,81],directionOccurrences:144,mixedOccurrences:43,discussionPercent:29.9},
  bertholon:{consecutiveReferrals:490,positionalNystagmus:100,centralEvidence:12},
  koohi:{eligibleAdults:71,ageRange:[21,91],comparisonTotals:{peripheral:9,central:6},motionYes:[0,6],vomitingYes:[0,4],
    printedMotionZMagnitude:3.8,printedMotionP:0.0003,printedVomitingZ:-2.9,printedVomitingP:0.004}
};
function pz(a) {
  const b=12,n=65536,h=(b-a)/n,f=x=>Math.exp(-x*x/2);
  let s=f(a)+f(b);
  for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+i*h);
  return s*h*Math.sqrt(2/Math.PI)/3;
}
function choose(n,k){
  if(k<0||k>n)return 0;
  let o=1;
  k=Math.min(k,n-k);
  for(let j=1;j<=k;j++)o=o*(n-j+1)/j;
  return o;
}
function audit(yes) {
  const m=[counts.koohi.comparisonTotals.peripheral,counts.koohi.comparisonTotals.central].map((r,i)=>[yes[i],r-yes[i]]);
  const [[a,b],[c,d]]=m, n=a+b+c+d, den=(a+b)*(c+d)*(a+c)*(b+d), determinant=a*d-b*c;
  const chi=n*determinant**2/den, z=Math.sign(determinant)*Math.sqrt(chi);
  const chiYates=n*Math.max(0,Math.abs(determinant)-n/2)**2/den;
  const w=x=>choose(a+c,x)*choose(b+d,a+b-x), pObs=w(a);
  let exact=0;
  for(let x=0;x<=a+b;x++)if(w(x)<=pObs)exact+=w(x);
  return {table:m,pearsonChiSquared:chi,pearsonZ:z,pearsonTwoSidedP:pz(Math.abs(z)),yatesTwoSidedP:pz(Math.sqrt(chiYates)),
    fisherProbabilityOrderedTwoSidedP:exact/choose(n,a+b)};
}
const {eligiblePeople,directionOccurrences,mixedOccurrences,discussionPercent}=counts.macdonald;
const peopleNumeratorWindow=[discussionPercent-.05,discussionPercent+.05].map(p=>p/100*eligiblePeople);
const cx=counts.koohi;
const pFromRoundedZWindow=[pz(cx.printedMotionZMagnitude+.05),pz(cx.printedMotionZMagnitude-.05)];
const printedPRoundWindow=[cx.printedMotionP-.00005,cx.printedMotionP+.00005];
const o={counts,macdonald:{mixedPercentOfOccurrences:100*mixedOccurrences/directionOccurrences,peopleNumeratorWindow,
  compatibleIntegerN:Math.ceil(peopleNumeratorWindow[0])<peopleNumeratorWindow[1]},
  bertholon:{centralPercentOfPositionalFindings:100*counts.bertholon.centralEvidence/counts.bertholon.positionalNystagmus,
  centralPercentOfReferralFrame:100*counts.bertholon.centralEvidence/counts.bertholon.consecutiveReferrals},
  koohi:{sameZNormalTwoSidedAtPrintedMagnitude:pz(cx.printedMotionZMagnitude),pFromRoundedZWindow,printedPRoundWindow,
    windowsDisjoint:pFromRoundedZWindow[1]<printedPRoundWindow[0],motion:audit(cx.motionYes),vomitingPositiveControl:audit(cx.vomitingYes)}};
if(o.macdonald.compatibleIntegerN||!o.koohi.windowsDisjoint||o.koohi.vomitingPositiveControl.pearsonTwoSidedP.toFixed(3)!=="0.004")throw Error("Publication checks");
console.log(JSON.stringify(o,null,2));
