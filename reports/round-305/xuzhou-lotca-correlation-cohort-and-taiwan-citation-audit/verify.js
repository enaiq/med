"use strict";
const fs=require("node:fs"),path=require("node:path");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const w=a.xuzhou, t=a.taiwan.quotedCorrelation, groups=w.studyRoles;
const nStroke=groups.cognitiveImpairmentStroke.n+groups.strokeControls.n;
const fromAbstract=groups.cognitiveImpairmentStroke.n;
const rounded=Number(w.abstract.r).toFixed(2);
const dir=w.separateDirectionCheck;
const diffs=dir.subtotalLabelOrder.map((id,i)=>({field:id,table:dir.tableIVSigns[i],discussion:dir.discussionSigns[i],opposite:dir.tableIVSigns[i]==="<" && dir.discussionSigns[i]===">"}));
const out={
 oppositePrintedDirections:{comparison:dir.comparison,fields:diffs,oppositeCount:diffs.filter(v=>v.opposite).length},
 source:a.articleId,
 shownCoefficientsAgree:w.abstract.r===w.results.r && w.results.r===w.tableII.r,
 shownPIndicatorsAgree:w.abstract.p===w.results.p && w.results.p===w.tableII.p,
 sourceNByLabel:{abstractRole:fromAbstract,twoStrokeGroups:nStroke,resultsPrecedingPopulation:w.results.precedingStrokeN,tableII:nStroke===w.tableII.n?w.tableII.n:null,healthyControlsSeparate:groups.healthyControls.n},
 citedRoundedR:rounded,
 citationPrecisionMatch:rounded===t.r && t.p===w.abstract.p
};
if(!out.shownCoefficientsAgree||!out.shownPIndicatorsAgree||!out.citationPrecisionMatch||!out.sourceNByLabel.tableII||fromAbstract===nStroke||out.oppositePrintedDirections.oppositeCount!==3)throw Error("unexpected text-check result");
console.log(JSON.stringify(out,null,2));
