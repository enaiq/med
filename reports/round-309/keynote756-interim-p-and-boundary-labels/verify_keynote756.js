"use strict";
function check(e){
 const ok=(value,key)=>{if(!value)throw new Error(key);};
 const s=e.sources,a=s.article,b=s.bulletin,c=s.chinesePeer,m=s.authorConference;
 ok(e.trial.id==="NCT03725059" && e.trial.minimumAge===18,"trial");
 ok(a.rates.join()===b.rates.join() && a.rates.join()===m.rates.join() && a.reportedDifferencePP===b.reportedDifferencePP && a.reportedDifferencePP===m.reportedDifferencePP,"first comparison");
 ok(b.printedP===a.prespecifiedCriterion && a.testedP===m.testedP && a.testedP===c.correctOverallP,"criterion versus observation");
 const ratio=Math.round(a.prespecifiedCriterion/a.testedP);
 ok(ratio===100 && a.randomizedArms.reduce((x,y)=>x+y,0)===a.cohortTotal,"arithmetic check");
 ok(c.subgroups.length===a.subgroups.length,"row count");
 const inclusive=entry=>entry.operator===">=";
 const roleDifferences=c.subgroups.map((x,i)=>{
  const y=a.subgroups[i];
  ok(y.slot===x.slot && y.n===x.n && !inclusive(x) && inclusive(y),"same size, different inclusion at equality");
  return {slot:x.slot,n:x.n,containsEndpoint:[inclusive(x),inclusive(y)]};
 });
 return {trial:e.trial.id,observedP:a.testedP,criterion:a.prespecifiedCriterion,ratio,armTotal:a.cohortTotal,roleDifferences};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
 const fs=require("node:fs"), path=require("node:path");
 console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
