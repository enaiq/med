"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const n=x.cohortAsPublished,a=x.overall.publishedAbnormalN;
const margins=x.comparators.map(z=>{
 const b=z.publishedAbnormalN,k=z.publishedWcstAbnormalAmongComparatorNormalN;
 const min=Math.max(0,a-b),max=Math.min(a,n-b);
 return {comparator:z.tool,reportedNormalWithWcstAbnormal:k,sameCompleteGroupAllowedRange:[min,max],compatible:k>=min&&k<=max,shortfallRelativeToMinimum:Math.max(0,min-k)};
});
const printedRateChecks=[x.overall,...x.comparators].map(z=>({tool:z.tool,printedPercent:z.publishedPercent,computedPercent:(100*z.publishedAbnormalN/n).toFixed(2)}));
if(margins[0].compatible||margins[0].shortfallRelativeToMinimum!==1||!margins.slice(1).every(v=>v.compatible)||!printedRateChecks.every(v=>v.printedPercent===v.computedPercent))throw Error("unexpected");
console.log(JSON.stringify({publication:x.publicationKey,conditionalGroupN:n,margins,printedRateChecks},null,2));
