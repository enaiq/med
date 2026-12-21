"use strict";
const fs = require("node:fs");
const path = require("node:path");
const a = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"), "utf-8"));
const sum = x => x.reduce((s,v)=>s+v,0);
const [mDigits, fDigits] = a.mean_female_round_digits;
const means = a.group_tpiadl_total_means, sizes = a.group_sizes;
function scan(N, printed, digits, mult, lo, hi) {
  const unit=10**digits, d=Math.round(printed*unit), out=[];
  for(let k=lo;k<=hi;k++) if (2*Math.abs(mult*unit*k-d*N)<=N) out.push(k);
  return out;
}
const possible = (n, m) => scan(n,m,mDigits,1,n*a.integer_raw_total_domain[0],n*a.integer_raw_total_domain[1]);
const totals = sizes.map((n,i)=>possible(n,means[i]));
const totalN = sum(sizes), female=sum(a.group_female_counts), actual=100*female/totalN;
const issuesAsWhole = scan(totalN,a.whole_sample_female_percent_printed,fDigits,100,0,totalN);
const possibleIfOneLess = scan(totalN-1,a.whole_sample_female_percent_printed,fDigits,100,0,totalN-1);
const half=0.5/(10**mDigits), hc=sizes[0], center=means[0], possibleAt48=possible(hc-1,center);
const neg=totalN-a.roc_paper_counts.vad, pos=a.roc_paper_counts.vad, reported=a.roc_results;
const tp=scan(pos,reported.sensitivity_percent,1,100,0,pos)[0];
const tn=scan(neg,reported.specificity_percent,1,100,0,neg)[0];
const fp=neg-tn, fn=pos-tp, ppv=100*tp/(tp+fp), npv=100*tn/(tn+fn);
const npvRoundedInTwoSteps=Math.round(Math.round(npv*10)/10);
const checks={rawHc49Solutions:totals[0].length, otherColumnsEachClose:totals.slice(1).every(x=>x.length===1),
  completeSexRateHasNoIntegerForPrinted55_2:issuesAsWhole.length===0,
  oneLessIsCompatible:possibleIfOneLess.length===1&&possibleIfOneLess[0]===female,
  ppvReproduces:Math.round(ppv)===reported.ppv_percent,
  modestDoubleRoundingMatchesNpv:npvRoundedInTwoSteps===reported.npv_percent};
if(checks.rawHc49Solutions!==0||!Object.entries(checks).slice(1).every(([,v])=>v)) throw new Error(JSON.stringify(checks));
console.log(JSON.stringify({groupSizes:sizes, printedMeanIntegerTotals:totals,
  healthyControl:{n:hc, printed:center, integerSumWindowClosed:[hc*(center-half),hc*(center+half)], neighboringMeans:[254/hc,255/hc], possibleTotalsIf48:possibleAt48},
  femaleCount:{fromTable:female, totalN, reconstructedPercent:actual, possibleCountsForPrintedPercent:issuesAsWhole,
    possibleCountsAtOneLess:possibleIfOneLess, ifSameFemaleCountAndOneLessPercent:100*female/(totalN-1)},
  rocCrossCheck:{pos,neg,tp,tn,fp,fn,ppvPercent:ppv,npvPercent:npv,npvNearestInteger:Math.round(npv),npvRoundedInTwoSteps},checks},null,2));
