"use strict";
function check(e) {
  const assert=(ok,label)=>{if(!ok) throw new Error(label);};
  const p=e.platform, a=e.original, t=e.trial, c=e.controls;
  assert(t.registry===c.registry.registryLabel && t.phase===3 && t.minAgeEligibility>=18,"trial");
  assert(p.cutoff===t.cutoff && p.randomized.join()===t.randomized.join(),"date and order");
  assert(a.doi===c.domesticOfficial.referencedDoi && a.authorLead.endsWith("Yamada"),"original cited identity");
  assert(p.citation.lead!==a.authorLead && p.citation.journal!==a.journal && p.citation.statedIssueMonth!==a.issueMonth,"citation fields");
  assert(a.online<a.issueMonth && a.online<p.posted && c.separateConference.issueMonth<a.online && c.separateConference.doi!==a.doi,"version dates");
  assert(p.pfs.control.median===a.pfs.control.median && p.pfs.control.ci[1]===a.pfs.control.ci[1],"control positive check");
  assert(JSON.stringify(p.pfs.experimental)===JSON.stringify(a.pfs.experimental),"experimental positive check");
  for(const k of ["hazardRatio","hazardRatioCI","noninferiorityP","superiorityP"]) assert(JSON.stringify(p.pfs[k])===JSON.stringify(a.pfs[k]),k);
  const deltaTenths=Math.round(10*p.pfs.control.ci[0])-Math.round(10*a.pfs.control.ci[0]);
  assert(deltaTenths===3,"printed lower endpoint");
  const randomized=t.randomized.reduce((s,n)=>s+n,0);
  const primary=t.primaryAnalysis.reduce((s,n)=>s+n,0);
  assert(randomized===487 && primary===484 && t.randomized.every((n,i)=>n>=t.primaryAnalysis[i]),"group sums");
  return {trial:t.registry,citation:{lead:[p.citation.lead,a.authorLead],journal:[p.citation.journal,a.journal],issueMonth:[p.citation.statedIssueMonth,a.issueMonth]},lowerCI:{platform:p.pfs.control.ci[0],original:a.pfs.control.ci[0],differenceMonths:deltaTenths/10},randomized,primary};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
  const fs=require("node:fs"), path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
