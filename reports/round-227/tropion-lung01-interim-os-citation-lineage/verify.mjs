import { readFileSync } from 'node:fs';

const compare = (d) => {
  const eq = (a,b) => a.map((v,i) => v===b[i]);
  const count = a => a.filter(Boolean).length;
  const verify = (c,msg) => { if(!c) throw new Error(msg); };
  const fields = {};
  for(const k of ["os","pfs","orr","n"]) {
    fields[k] = {domesticVsInterim:eq(d.domestic[k],d.early[k]),domesticVsFinal:eq(d.domestic[k],d.final[k])};
  }
  const closestTenthPercent = (x,n) => (Math.floor((2*1000*x+n)/(2*n))/10).toFixed(1);
  const recomputedOrr = d.final.orrResponses.map((x,i) => closestTenthPercent(x,d.final.n[i]));
  const m = d.final.os.slice(0,2).map((x,i)=>(Number(x)-Number(d.early.os[i])).toFixed(1));
  verify(d.domestic.referencesFinalDoi===d.final.doi, "reference [44]");
  verify(count(fields.os.domesticVsInterim)===5&&count(fields.os.domesticVsFinal)===0,"OS printed tuple");
  verify(count(fields.pfs.domesticVsInterim)===6&&count(fields.pfs.domesticVsFinal)===6,"PFS control");
  verify(count(fields.orr.domesticVsInterim)===2&&count(fields.orr.domesticVsFinal)===2,"ORR control");
  verify(count(fields.n.domesticVsInterim)===2&&count(fields.n.domesticVsFinal)===2,"allocation control");
  verify(count(eq(recomputedOrr,d.domestic.orr))===2,"ORR numerators");
  verify(m.join("/") === "0.5/0.8","median changes");
  return {trial:d.trial,linkedReference:d.domestic.rowCitation,referenceIdentity:d.final.doi,
          osFields:d.arrays.os,fieldComparisons:fields,randomizedTotal:d.final.n.reduce((a,b)=>a+b,0),
          orr:{numerators:d.final.orrResponses,denominators:d.final.n,rounding:"nearest 0.1 percentage point",recomputedPercent:recomputedOrr},
          finalMinusInterimArmMedianOsMonths:m};
};
const source = JSON.parse(readFileSync(new URL('./source-values.json', import.meta.url), 'utf8'));
process.stdout.write(JSON.stringify(compare(source), null, 2) + '\n');
