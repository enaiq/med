"use strict";
function check(e) {
  const assert=(ok,label)=>{if(!ok)throw new Error(label);};
  const j=e.jama, x=e.xiao, f=e.farooq, b=e.referenceIndex;
  assert(e.trial.minimumAge===18 && e.trial.nct==="NCT02921256","registered adult trial");
  assert(x.prose.statistic==="Median" && j.statistic==="Mean" && b.earlySecond.statistic===j.statistic,"statistic type");
  assert(x.prose.control===j.experimental && x.prose.experimental===j.control,"arm order");
  assert(x.table.orderedValues.join() === [j.experimental,j.control].join(),"positive control in same paper");
  assert(j.control===b.earlySecond.control && j.experimental===b.earlySecond.experimental && j.p===x.prose.p && j.p===b.earlySecond.p,"actual second-comparison report");
  assert(x.prose.references.join()==="60" && x.table.references.join()==="60,61" && b.earlyFirst.year===2019 && x.prose.comparisonDescribed===j.phaseComparison,"published references");
  assert(f.bibliography.doi===j.doi && f.prose.reference===24 && !f.table.armQualifierInNCell,"paper and table qualifier");
  const total=j.randomized.control+j.randomized.experimental;
  assert(f.table.shown===j.randomized.control && total===185 && total===j.totalRandomized,"participants");
  const pcr=["experimental","control"].map(arm=>Math.round(1000*j.pcr[arm].numerator/j.pcr[arm].denominator)/10);
  assert(pcr.join()===f.table.pcr.join(),"percentage positive control");
  const difference=(a,b)=>Math.round((a-b)*100)/100;
  return {nct:e.trial.nct,firstReports:[b.earlyFirst.doi,b.earlySecond.doi],differenceNAR:{firstReport:difference(j.experimental,j.control),xiaoProse:difference(x.prose.experimental,x.prose.control)},denominators:{shown:f.table.shown,control:j.randomized.control,experimental:j.randomized.experimental,total},pcr};
}
if(typeof require==="function" && typeof module!=="undefined" && require.main===module) {
  const fs=require("node:fs"), path=require("node:path");
  console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
