"use strict";
const fs = require("node:fs");
const path = require("node:path");
const x = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const c = x.fields.chinese, e = x.fields.english, s = x.fields.publishedTerminology;
const compare = (a,b) => a.length===b.length && a.every((v,i)=>v===b[i]);
const out = {
  paper: x.paper,
  sharedAbbreviation: c.abbreviation===e.abbreviation && e.abbreviation===s.abbreviation,
  methodsWording: {chineseAsPrinted:c.methodsStatistic, englishAsPrinted:e.methodsStatistic, conventionalEnglish:s.name, englishExactMatchToConventional:e.methodsStatistic===s.name},
  reportedResultFields: {sameInterRaterDisplay:compare(c.interRater,e.interRater), sameRetestDisplay:compare(c.retest,e.retest), endpointsCompared:c.interRater.length+c.retest.length}
};
if(!out.sharedAbbreviation || out.methodsWording.englishExactMatchToConventional || !out.reportedResultFields.sameInterRaterDisplay || !out.reportedResultFields.sameRetestDisplay) throw Error("Unexpected result");
console.log(JSON.stringify(out,null,2));
