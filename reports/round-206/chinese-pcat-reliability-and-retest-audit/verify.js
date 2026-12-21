"use strict";
const fs=require("node:fs"), path=require("node:path");
const {bmj2020:b}=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function openWindow(s) {
 const digits=s.split(".")[1].length, den=10**digits, center=Math.round(Number(s)*den);
 return [(2*center-1)/(2*den),(2*center+1)/(2*den)];
}
const k=b.itemCount, rUpper=openWindow(b.maximumPublishedCorrectedItemTotal)[1];
function q(a){return 1-a*(k-1)/k;}
function rNeed(a){const u=q(a);return (1-u)/Math.sqrt(u*(k-2+u));}
const alphaWindow=openWindow(b.totalAlphaUnderTwoComponentNarrative), qMax=q(alphaWindow[0]);
const rLower=rNeed(alphaWindow[0]);
let lo=0,hi=1;for(let i=0;i<60;i++){
  const m=(lo+hi)/2;
  if(rNeed(m)<=rUpper)lo=m;else hi=m;
}
const g=b.testRetestPearson, changed=Object.keys(g.results).filter(f=>g.results[f]!==g.discussion[f]);
console.log(JSON.stringify({
 itemCount:k,totalScoreRange:[k*b.minimumPerItem,k*b.maximumPerItem],
 wholeScaleAlphaIntervals:{
  threeComponent:openWindow(b.totalAlphaUnderThreeComponentNarrative),
  twoComponent:alphaWindow
 },
 sameSampleOriginalAlphaAndCorrectedItemRestNecessaryCondition:{
  qMaxAtReportedAlphaLower:qMax,rNeededAtReportedAlphaLower:rLower,
  largestRoundedCorrectedCorrelationUpper:rUpper,
  excess:rLower-rUpper,
  alphaUpperCompatibleWithReportedCorrelationCeiling:hi,
  nominalAlpha065NecessaryCorrelationLower:rNeed(Number(b.totalAlphaUnderThreeComponentNarrative)),
  excludesCommonOriginalAlphaAndItemRestWithinRounding:rLower>rUpper
 },
 retestPearsonRolesChanged:changed,
 samePrintedNumeralsForDifferentStatistics:Object.keys(b.twoFactorInternalConsistencyAlpha).filter(k=>b.twoFactorInternalConsistencyAlpha[k]===b.discussionTestRetestICC[k])
},null,2));
