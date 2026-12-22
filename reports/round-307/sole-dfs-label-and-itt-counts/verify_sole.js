"use strict";
function check(e){
 const ok=(x,m)=>{if(!x)throw new Error(m);};
 const a=e.author,m=e.carriers.medsci,d=e.carriers.dxy;
 ok(e.trial.nct==="NCT00553410" && d.targetPii===a.pii && m.sameCitedReport,"sources");
 ok(m.readout.rates.join()===a.readout.rates.join() && d.readout.rates.join()===a.readout.rates.join() && m.readout.hr===a.readout.hr && m.readout.ci.join()===a.readout.ci.join(),"same published estimates");
 ok(m.endpointLabel==="PFS" && a.endpointLabel==="DFS" && d.endpointLabel==="DFS","endpoint labels");
 ok(a.time.months===m.time.months && a.time.summary==="median" && m.time.summary==="mean","followup summary");
 const itt=a.itt.arms.reduce((x,y)=>x+y,0);
 ok(itt===a.itt.total && itt===d.totalIntroducedBeforeRandomization && a.randomizedTotal-itt===33,"count roles");
 return {nct:e.trial.nct,rates:a.readout.rates,endpoint:[m.endpointLabel,a.endpointLabel],followup:[m.time.summary,a.time.summary],randomized:a.randomizedTotal,ITT:itt,difference:a.randomizedTotal-itt};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
  const fs=require("node:fs"), path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
