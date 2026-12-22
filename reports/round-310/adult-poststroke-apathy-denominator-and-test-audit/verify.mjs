// Run: node verify.mjs > results.json
// Inputs exclusively the published aggregate cells of Gao et al., Tables 2–4.
const grouped = [
  {apathy: false, n:180, tia:16, subtypes:[59,92,2,5,6]},
  {apathy: true, n:64, tia:4, subtypes:[19,38,1,0,2]},
];
// Pearson χ²(1) survival = two-sided normal tail at sqrt(χ²).
function sf1(x) {
  const a=Math.sqrt(x), z=12, n=4096, h=(z-a)/n;
  const f=t=>Math.sqrt(2/Math.PI)*Math.exp(-t*t/2);
  let s=f(a)+f(z);
  for(let i=1;i<n;i++) s+=(i%2?4:2)*f(a+i*h);
  return s*h/3;
}
const countSum=(a,b)=>a+b;
const d=x=>Number(x.toFixed(10));
const n=grouped.map(r=>r.n).reduce(countSum);
const tia=grouped.map(r=>r.tia).reduce(countSum);
const minorN=n-tia;
const subtypeTotals=grouped[0].subtypes.map((x,i)=>x+grouped[1].subtypes[i]);
const printed=[32.0,53.3,1.2,2.0,3.3];
const pct=(a,b)=>Number((100*a/b).toFixed(1));
const subtypeByDenom=subtypeTotals.map((x,i)=>({label:"甲乙丙丁戊"[i], count:x, printedPercent:printed[i], all244:pct(x,n), minorStroke224:pct(x,minorN)}));
if (subtypeTotals.reduce(countSum)!==minorN || !subtypeByDenom.every(r=>r.printedPercent===r.all244 && r.all244!==r.minorStroke224)) throw Error("denominator check");
function pearson(a,b,N,M){
  const c=N-a,w=M-b;
  return (N+M)*(a*w-b*c)**2/(N*M*(a+b)*(c+w));
}
function choose(n,k){
  if(k<0||k>n)return 0n;
  let v=1n;
  for(let j=1;j<=Math.min(k,n-k);j++)v=v*BigInt(n-j+1)/BigInt(j);
  return v;
}
function fisher(a,b,N,M) {
  const hits=a+b,total=N+M, den=choose(total,M);
  const weight=k=>choose(hits,k)*choose(total-hits,M-k);
  const observed=weight(b);
  let higher=0n,two=0n;
  for(let k=Math.max(0,hits-N);k<=Math.min(hits,M);k++){
    const w=weight(k);
    if(k>=b) higher+=w;
    if(w<=observed) two+=w;
  }
  return {alternativeHigherProportionSecondGroup:d(Number(higher)/Number(den)), twoSidedByProbabilityOrdering:d(Number(two)/Number(den))};
}
function row(label, a, b, printedChi, printP){
  const x=pearson(a,b,180,64);
  return {label,positiveCounts:[a,b],denominators:[180,64],printedChi,printedP:printP,ordinaryPearsonChiDf1:d(x),ordinaryPearsonP:d(sf1(x)),printedChiDf1P:d(sf1(printedChi))};
}
const cognitive={...row("认知分类",83,38,3.323,".047"), fisher:fisher(83,38,180,64)};
const controls=[
  row("睡眠障碍",50,30,7.814,".005"),
  row("焦虑",69,36,6.182,".013"),
  row("抑郁",32,30,21.090,"<.001"),
];
if (Number(cognitive.ordinaryPearsonChiDf1.toFixed(3))!==cognitive.printedChi ||
    Number(cognitive.ordinaryPearsonP.toFixed(3))===.047 ||
    Number(cognitive.fisher.alternativeHigherProportionSecondGroup.toFixed(3))!==.047 ||
    !controls.every(x=>Number(x.ordinaryPearsonChiDf1.toFixed(3))===x.printedChi && (x.printedP.startsWith("<") ? x.ordinaryPearsonP<.001 : Number(x.ordinaryPearsonP.toFixed(3))===Number(x.printedP)))) throw Error("chi-square check");
console.log(JSON.stringify({publishedGroupCounts:{all:n,tia,minorStroke:minorN,apathyTotal:grouped[1].n,apathyTia:grouped[1].tia,apathyMinorStroke:grouped[1].n-grouped[1].tia},subtypeByDenom,cognitive,controls},null,2));
