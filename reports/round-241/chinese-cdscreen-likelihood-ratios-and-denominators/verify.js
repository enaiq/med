'use strict';
const fs=require('node:fs'),path=require('node:path');
const d=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const u=d.ultraBrief,l=d.otherVersion;
const check=(test,msg)=>{if(!test)throw Error(msg);};
function near(k,n,t,scale,mode){
  const x=2*scale*k,lo=(2*t-1)*n,hi=(2*t+1)*n;
  return mode==='halfEven'?((x>lo&&x<hi)||((t%2===0)&&(x===lo||x===hi))):x>=lo&&x<hi;
}
function candidates(n,z,mode){
 const a=[];
 for(let p=1;p<n;p++){
  const m=n-p;
  for(let tp=1;tp<=p;tp++)if(near(tp,p,z.sensitivity,z.scale,mode)){
   for(let tn=1;tn<=m;tn++)if(near(tn,m,z.specificity,z.scale,mode)){
     const fp=m-tn,fn=p-tp;
     if(near(tp,tp+fp,z.ppv,z.scale,mode)&&near(tn,tn+fn,z.npv,z.scale,mode))a.push({tp,fn,fp,tn});
   }
  }
 }
 return a;
}
function ratios(se,sp){return {positive:se/(1-sp),negative:(1-se)/sp};}
function int2(x){return Number(x.toFixed(2));}
function trim2(x){return Math.trunc(100*x)/100;}
function formatting(v,fn){return {positive:fn(v.positive),negative:fn(v.negative)};}
const cells=candidates(u.n,u.display,'halfUp');
const cellsEven=candidates(u.n,u.display,'halfEven');
check(cells.length===1&&JSON.stringify(cells)===JSON.stringify(cellsEven),'ultra count');
const z=cells[0];
const exact={se:z.tp/(z.tp+z.fn),sp:z.tn/(z.tn+z.fp),ppv:z.tp/(z.tp+z.fp),npv:z.tn/(z.tn+z.fn)};
const binaryROCarea=(exact.se+exact.sp)/2;
const seShown=u.display.sensitivity/u.display.scale,spShown=u.display.specificity/u.display.scale;
const hs=0.5/u.display.scale;
const exactRatios=ratios(exact.se,exact.sp),shownRatios=ratios(seShown,spShown);
const fullWindowLRNeg=[(1-seShown-hs)/(spShown+hs),(1-seShown+hs)/(spShown-hs)];
const amounts={
 exactFromCandidate:exactRatios,exactConventionalTwoDecimals:formatting(exactRatios,int2),exactTruncatedTwoDecimals:formatting(exactRatios,trim2),
 fromDisplayedPercentages:shownRatios,displayedPercentagesConventionalTwoDecimals:formatting(shownRatios,int2),displayedPercentagesTruncated:formatting(shownRatios,trim2),
 fullWindowLRNeg
};
check(fullWindowLRNeg.every(x=>int2(x)===.05)&&amounts.displayedPercentagesTruncated.positive===u.display.lrPosTwoDecimals&&amounts.displayedPercentagesTruncated.negative===u.display.lrNegTwoDecimals,'ultra display');
const denoms={};
for(const mode of ['halfUp','halfEven']){
 const r=[];
 const a=l.display;
 for(let p=1;p<l.enrolled;p++)for(let fn=1;fn<p;fn++){
   if(!near(p-fn,p,a.sensitivity,a.scale,mode))continue;
   for(let tn=1;p+tn<=l.enrolled;tn++)if(near(tn,tn+fn,a.npv,a.scale,mode))r.push(p+tn);
 }
 denoms[mode]=[...new Set(r)].sort((x,y)=>x-y);
}
const a=l.display, hs2=.5/a.scale;
const dx=1-a.sensitivity/a.scale,dy=1-a.npv/a.scale;
const falseNegativeIntervalAt908=[
 l.enrolled/(1/(dx-hs2)+1/(dy-hs2)-1),
 l.enrolled/(1/(dx+hs2)+1/(dy+hs2)-1)
];
const fullNGridCount=candidates(l.enrolled,l.display,'halfUp').length;
check(fullNGridCount===0&&falseNegativeIntervalAt908[0]>6&&falseNegativeIntervalAt908[1]<7,'full bound');
check(denoms.halfUp.length===14&&JSON.stringify(denoms.halfUp)===JSON.stringify(denoms.halfEven),'partial grids');
console.log(JSON.stringify({
 ultraBrief:{n:u.n,compatibleCountsUnderFullEqualPersonGrid:cells,exact,likelihoodRatio:amounts,binaryInputROCarea:binaryROCarea,binaryInputAUCdisplayMatches:Number(binaryROCarea.toFixed(3))===u.display.aucThreeDecimals},
 otherVersion:{explicitlyEnrolled:l.enrolled,conditioning:"All four metrics same complete equal-weight analysis; Sp and PPV 100.00% force FP=0 for any n≤908",compatibilityAtFullN:fullNGridCount,falseNegativeIntervalAt908,illustrativePossibleSubsetDenominators:denoms}
},null,2));
