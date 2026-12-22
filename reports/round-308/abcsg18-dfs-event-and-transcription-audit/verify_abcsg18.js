"use strict";
function check(e) {
 const ok=(x,m)=>{if(!x)throw new Error(m);};
 const a=e.sources.author2019,c=e.sources.cma,p=e.sources.domesticPeer;
 ok(e.mother.id==="NCT00556374" && p.citedIssue===a.issue && p.reference===58,"linked 2019 record");
 ok(a.events.join()===c.eventsAsPrinted.join() && a.countsByArm.join()===c.countsByArm.join(),"counts matched");
 const rounded=a.events.map((n,i)=>Math.round(1000*n/a.countsByArm[i])/10);
 ok(rounded.join()===c.reportedPercentages.join() && rounded.join()===a.reportedPercentages.join(),"fractions");
 ok(a.dfs8.experimental.rate===c.dfs8.experimental.rate && a.dfs8.experimental.ci[0]===c.dfs8.experimental.ci[0] && JSON.stringify(a.dfs8.control)===JSON.stringify(c.dfs8.control),"eight-year positive controls");
 const delta=Math.round(10*c.dfs8.experimental.ci[1])-Math.round(10*a.dfs8.experimental.ci[1]);
 ok(delta===1 && a.dfs8.experimental.ci[1]===p.experimentalDfs8UpperCI,"upper limits");
 ok(a.coxP===c.coxP && a.hr===c.hr && a.analysisDescriptor.includes("multiplicity") && p.multiplicityWording.includes("多重性"),"same Cox statistic, actual qualification");
 return {trial:e.mother.id,events:a.events,rounded,upperCI:{translation:c.dfs8.experimental.ci[1],original:a.dfs8.experimental.ci[1],differencePercentagePoints:delta/10},coxP:a.coxP};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
 const fs=require("node:fs"), path=require("node:path");
 console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
