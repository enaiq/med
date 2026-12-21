'use strict';
const fs=require('node:fs'),path=require('node:path');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const y=d.yeung, n=y.sampleSize,r=d.raiche;
const check=(p,msg)=>{if(!p)throw Error(msg);};
function size(q){return n.z**2/(n.margin**2)*n.p*q;}
const computedComplement=Number((1-n.p).toFixed(10)),literalN=size(n.qAsPrinted),complementN=size(computedComplement);
const plan={computedComplement,printedComplement:n.qAsPrinted,literalN,complementN,literalCeil:Math.ceil(literalN),complementCeil:Math.ceil(complementN),
 targetRoundedByInflation:Math.round(n.minimumAsPrinted*(1+n.allowedAttrition)),
 targetCeilForRetainingReportedMinimum:Math.ceil(n.minimumAsPrinted/(1-n.allowedAttrition))};
check(plan.complementCeil===n.minimumAsPrinted&&plan.literalCeil!==n.minimumAsPrinted&&plan.targetRoundedByInflation===n.targetAsPrinted,'sample size');
const q=y.motherCitation;
const totalRange=Array.from({length:q.maxScore+1},(_,j)=>j);
const wording={scoresInOnlyOnePrintedBoundary:totalRange.filter(j=>(j>q.methodStrictlyMoreThan)!==(j>=q.discussionInclusiveAtLeast)),
 methodParentheticalMatchesOriginal:q.methodParenthetical===r.cutoffInclusiveAtLeast,
 discussionMatchesOriginal:q.discussionInclusiveAtLeast===r.cutoffInclusiveAtLeast,
 originalSpecificityPct:r.specificityPct,methodMinusOriginalPctPoints:Number((q.methodSpecificityPct-r.specificityPct).toFixed(4)),
 introMatchesOriginal:q.introSpecificityPct===r.specificityPct,discussionMatchesOriginalSpecificity:q.discussionSpecificityPct===r.specificityPct};
check(wording.scoresInOnlyOnePrintedBoundary.join(',')==='3'&&wording.introMatchesOriginal&&wording.discussionMatchesOriginalSpecificity,'citation');
const f=y.pca,cols=f.correlationUnits,[v,w]=f.topEigenvalues;const tol=.005;
const pct=x=>100*x/cols;
const interval=[pct(v-tol+w-tol),pct(v+tol+w+tol)];
const roundWindow=[f.printedResultCumulativePct-.05,f.printedResultCumulativePct+.05];
const pca={firstPct:pct(v),secondPct:pct(w),directCumPct:pct(v+w),roundedInputCumulativeBoundsPct:interval,
 cumulativeOverlapWithPrintedThreeSig:[Math.max(interval[0],roundWindow[0]),Math.min(interval[1],roundWindow[1])],
 firstMatchesDiscussedInteger:Math.round(pct(v))===f.printedDiscussionFirstPct,
 printedCumulativeAndDiscussionSecondEqual:f.printedResultCumulativePct===f.printedDiscussionSecondPct};
check(pca.cumulativeOverlapWithPrintedThreeSig[0]<pca.cumulativeOverlapWithPrintedThreeSig[1]&&pca.firstMatchesDiscussedInteger,'PCA');
const N=y.groupN,P=y.referencePositiveN,M=N-P;
function numerator(n,desired){
 const arr=[];for(let k=0;k<=n;k++)if(2000*k>=(2*desired-1)*n && 2000*k<(2*desired+1)*n)arr.push(k);return arr;
}
const controls={n:N,referencePositive:P,referenceNegative:M,refPositivePct:100*P/N,possibleTN:numerator(M,y.mainSpecificityThousandths),sensitivityAtCompleteTP:P/P};
check(controls.possibleTN.join(',')==='93','reported full-cohort rate');
console.log(JSON.stringify({plan,wording,pca,controls},null,2));
