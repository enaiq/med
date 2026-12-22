// node verify.mjs > results.json
// Published group margins; the age pooling assumes one complete equal-weight variable.
const p={groupOrder:["dystonia","parkinsons_disease","essential_tremor","isolated_vocal_tremor"],
 n:[29,7,49,20],publishedCombinedN:105,ageOnsetGroupMeans:[53,58,56,67],ageOnsetCombinedMean:52,
 female:[22,6,23,14],male:[7,1,26,6],
 printedIsolatedGenderPct:[71,29],printedCombinedGenderPct:[62,38],isolatedAgeAtFirstEvaluationRange:[51,80]};
const sum=x=>x.reduce((a,b)=>a+b,0);
const r=(x,k=8)=>+x.toFixed(k);
const n=sum(p.n),age=p.ageOnsetGroupMeans.reduce((s,a,j)=>s+a*p.n[j],0)/n;
const iso=[p.female[3],p.male[3]].map(x=>100*x/p.n[3]);
const total=[sum(p.female),sum(p.male)];
const out={printed:p,
 isolated_sex_same_denominator:{count_sum:p.female[3]+p.male[3],percent:iso.map(x=>r(x)),published_pct:p.printedIsolatedGenderPct},
 total_sex_control:{n,total,integer_pct:total.map(x=>Math.round(100*x/n))},
 onset_age_if_complete_equal_weight:{n,weighted_mean:r(age),group_rounding_enclosure:[r(age-.5),r(age+.5)],reported_total_rounding_enclosure:[p.ageOnsetCombinedMean-.5,p.ageOnsetCombinedMean+.5],gap_between_enclosures:r((age-.5)-(p.ageOnsetCombinedMean+.5))}
};
if(n!==p.publishedCombinedN||p.n.some((x,j)=>x!==p.female[j]+p.male[j])||iso.some((x,j)=>x===p.printedIsolatedGenderPct[j])||String(out.total_sex_control.integer_pct)!==String(p.printedCombinedGenderPct)||out.onset_age_if_complete_equal_weight.gap_between_enclosures<=0)throw Error("Published aggregate checks changed");
console.log(JSON.stringify(out,null,2));
