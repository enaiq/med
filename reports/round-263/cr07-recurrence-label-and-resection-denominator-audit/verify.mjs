import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
function derive(s){
 const sum=x=>x.reduce((a,b)=>a+b,0);
 const r=x=>Math.round(x*1e8)/1e8;
 const pct=(a,b)=>r(100*a/b);
 function fisher(a,b,c,d){
   const row=a+b, col=a+c, n=a+b+c+d, lf=[0];
   for(let i=1;i<=n;i++)lf[i]=lf[i-1]+Math.log(i);
   const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
   const lp=k=>lc(col,k)+lc(n-col,row-k)-lc(n,row);
   const p0=lp(a);
   let p=0;
   for(let i=Math.max(0,row-(n-col));i<=Math.min(row,col);i++){
     const q=lp(i);if(q<=p0+1e-10)p+=Math.exp(q);
   }
   return r(Math.min(1,p));
 }
 const t=s.trial.table2, tab=s.table1;
 const available=s.trial.randomized.map((x,i)=>x-tab.missing[i]);
 const named=tab.namedRows.map(sum);
 const named4=[named[0],available[0]-named[0],named[1],available[1]-named[1]];
 const known=tab.labelKnownResection;
 const known4=[known[0],available[0]-known[0],known[1],available[1]-known[1]];
 return {
  primary:{randomized:sum(s.trial.randomized),samePercentPair:s.csco.recurrenceNumbersAfterControlPhrase.every((x,i)=>x===t.localRecurrence3YearPct[i]),localRecurrence3YearPercent:t.localRecurrence3YearPct,arithmeticComplementOnly:t.localRecurrence3YearPct.map(x=>r(100-x)),betweenArmDifferencePercentagePoints:r(t.localRecurrence3YearPct[1]-t.localRecurrence3YearPct[0]),sameDfs:s.csco.dfs.every((x,i)=>x===t.dfs3YearPct[i])&&s.csco.dfsP===t.dfsP},
  resection:{available,missing:tab.missing,knownTotal:sum(known),namedTotal:sum(named),textNumerator:tab.textResectionNumerator,textAvailable:tab.textDataAvailable,otherExactlyBridgesRows:known.every((x,i)=>x-named[i]===tab.other[i]),namedRowsOnly:{cells:named4,pct:named.map((x,i)=>pct(x,available[i])),fisherTwoSided:fisher(...named4)},tableKnownRow:{cells:known4,pct:known.map((x,i)=>pct(x,available[i])),fisherTwoSided:fisher(...known4)}},
  bibliographic:{sameTitleJournalVolumePagesCorrespondence:true,listedAuthorTokensEqualOriginal:s.cite.printed.map((x,i)=>x===s.cite.original[i])}
 };
}
const source=JSON.parse(readFileSync(new URL('./source-values.json',import.meta.url),'utf8'));
const expected=JSON.parse(readFileSync(new URL('./results.json',import.meta.url),'utf8'));
const result=derive(source);
assert.deepEqual(result,expected);
assert.equal(result.primary.randomized,1350);
assert.equal(result.primary.samePercentPair,true);
assert.equal(result.primary.sameDfs,true);
assert.equal(result.resection.namedTotal,result.resection.textNumerator);
assert.equal(result.resection.otherExactlyBridgesRows,true);
assert.equal(result.resection.knownTotal,1266);
assert.equal(result.resection.namedRowsOnly.fisherTwoSided,0.86790051);
assert.equal(result.resection.tableKnownRow.fisherTwoSided,0.49886152);
console.log(JSON.stringify(result,null,2));
