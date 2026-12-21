"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const rd=(a,d=9)=>Number(a.toFixed(d)),sum=xs=>xs.reduce((s,e)=>s+e,0);
function denominators(count, printedTenths) {
  const low=2*printedTenths-1, high=2*printedTenths+1;
  const m=2000*count;
  let out=[];
  for(let n=count;n<=Math.floor(m/low);n++) if(m>=low*n&&m<high*n) out.push(n);
  return out;
}
function pearson(male,total) {
  const p=sum(male)/sum(total);
  const q=sum(male.map((y,i)=>{
    const n=total[i],delta=y-n*p;
    return delta**2/(n*p)+delta**2/(n*(1-p));
  }));
  return {chiSquare:rd(q),df:2,p:rd(Math.exp(-q/2))};
}
const grid=x.table1MaleCounts.map((m,i)=>denominators(m,x.table1MaleRateTenthsOfPercent[i]));
if(!grid.every(y=>y.length===1)) throw Error("unexpected public arithmetic");
const candidate=grid.map(z=>z[0]);
const e=x.emci,[a,b]=e.reportedLimits,half=.5*10**(-e.meanAndSdDecimals);
const muL=Math.max(a,e.printedMean-half),muH=Math.min(b,e.printedMean+half);
const mu=Math.min(muH,Math.max(muL,(a+b)/2));
const ceiling=Math.sqrt(e.n/(e.n-1)*(mu-a)*(b-mu));
const cQuot=(u,v)=>u.map((m,i)=>rd(m/v[i]*100,6));
console.log(JSON.stringify({
  cohort:{resultsPrinted:x.paperPrintedTotal,abstractMethodsTotal:x.abstractRecruitment.MCI+x.abstractRecruitment.NC,
    table1GroupSum:sum(x.table1Totals),table1MciGroupSum:sum(x.table1Totals.slice(1))},
  table1Sex:{percentFromPublishedHeader:cQuot(x.table1MaleCounts,x.table1Totals),integerDenominatorCandidatesByGroup:grid,
    candidateSum:sum(candidate),pearsonPublishedHeader:pearson(x.table1MaleCounts,x.table1Totals),pearsonCandidate:pearson(x.table1MaleCounts,candidate),
    candidateMinusEarlierAbstract:candidate.map((n,i)=>n-x.earlierAbstract.groupTotals[i])},
  sameScoreSameBaselineConditionalEmciSD:{upperSampleSD:rd(ceiling),lowerBoundFromPrintedSD:rd(e.printedSampleSD-half),
    maximumAtCompatibleMean:mu},
  positiveControlLastFollowupDementiaPercentFromPublishedHeader:cQuot(x.positiveControlLastFollowupAllDementiaCounts,x.table1Totals)
},null,2));
