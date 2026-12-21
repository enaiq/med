// Released aggregate fields and offline arithmetic only.
const pct=(k,n)=>100*k/n;
const rnd=(x,d=8)=>Number(x.toFixed(d));
const sum=x=>x.reduce((a,b)=>a+b,0);
const rounding=(k,n)=>Math.floor((200*k+n)/(2*n));
const nums=(n,goal)=>Array.from({length:n+1},(_,k)=>k).filter(k=>rounding(k,n)===goal);
function pctRows(max,goals) {
  const out=[];
  for(let n=1;n<=max;n++)for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++){
    const x=[a,b,n-a-b];
    if(x.every((q,i)=>rounding(q,n)===goals[i]))out.push(x);
  }
  return out;
}
function chi(m){
  const nr=m.map(sum), nc=m[0].map((_,j)=>m[0][j]+m[1][j]), nt=sum(nr);
  let x=0;
  m.forEach((r,i)=>r.forEach((o,j)=>{const e=nr[i]*nc[j]/nt;if(e<=0)throw Error("empty");x+=(o-e)**2/e;}));
  return x;
}
function normalTwoTail(z) {
  const x=Math.abs(z)/Math.SQRT2;let p=x,s=p;
  for(let i=1;i<=22;i++){p*=-x*x/i;s+=p/(2*i+1);}
  return 1-2*s/Math.sqrt(Math.PI);
}
const G={total:146,definite:73,probable:73,followed:43,stillAttacking:11,reportedAttackFreePct:74,reportedAdditionalStateAmongAttackFreePct:56,observedStopFrequencyGroupsPct:[43,43,13],stillAttackingFrequencyGroupsPct:[0,82,18],printedFrequencyP:.0285,printedFemaleOR:1.32,printedFemaleP:.0415};
const countAF=G.followed-G.stillAttacking;
const bothKnown=nums(countAF,G.reportedAdditionalStateAmongAttackFreePct)[0];
const other=pctRows(G.stillAttacking,G.stillAttackingFrequencyGroupsPct).filter(x=>sum(x)===G.stillAttacking);
if(other.length!==1)throw Error("still attacking groups");
const grids=pctRows(countAF,G.observedStopFrequencyGroupsPct).map(x=>{
  const chi2=chi([x,other[0]]);
  const p=Math.exp(-chi2/2);
  return {attackFreeFrequencyNumeratorCandidates:x,candidateDenominator:sum(x),stillAttackingFrequencyNumerators:other[0],PearsonChiSquare:rnd(chi2),p_df2:rnd(p),matchesFourDecimalP:p.toFixed(4)===G.printedFrequencyP.toFixed(4)};
});
const lowerSE=4/Math.sqrt(G.followed), orUpper=G.printedFemaleOR+.005;
const o={
  munich:{printed:G,attackFreeCountAtFollowUp:countAF,followUpPctOfDefinite:rnd(pct(G.followed,G.definite)),attackFreePctOfFollowed:rnd(pct(countAF,G.followed)),jointStateCountCandidateAt32:nums(countAF,G.reportedAdditionalStateAmongAttackFreePct),candidateJointStatePctAt43:rnd(pct(bothKnown,G.followed)),candidateJointStatePctAt73:rnd(pct(bothKnown,G.definite)),candidateCountAt73For56Pct:nums(G.definite,56),roundingAndPearsonChecks:grids,modelInfo:{upperInfoBound:G.followed/16,lowerModelSE:rnd(lowerSE),normalPBoundFromPrintedOR:rnd(normalTwoTail(Math.log(G.printedFemaleOR)/lowerSE)),normalPBoundAllowingTwoDecimalOR:rnd(normalTwoTail(Math.log(orUpper)/lowerSE))}},
  taipei:{printedAdultCohort:29,printedAnyRemissionCount:11,printedLongRemissionCount:6,anyRemissionPctAt29:rnd(pct(11,29)),longRemissionPctAt29:rnd(pct(6,29))}
};
if(grids.length!==2||grids.filter(g=>g.matchesFourDecimalP).length!==1||bothKnown!==18||o.munich.modelInfo.normalPBoundAllowingTwoDecimalOR<.64)throw Error("aggregate check");
console.log(JSON.stringify(o,null,2));
