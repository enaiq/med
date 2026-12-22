// node verify.mjs > results.json
// Only arithmetic on published aggregates from the German paper.
const p={cohort:100,rapid:19,regular:81,abstractRates:[92,5],resultsRates:[63,5],resultsPearson:38.81,otherGroupPrintedPercentOfAll:13,otherGroupPublishedRemission:92,rapidOtherPriorSigns:1};
const r=(x,d=8)=>+x.toFixed(d);
const rates=(n,d)=>100*n/d;
function possible(n,shown){return Array.from({length:n+1},(_,i)=>i).filter(i=>Math.round(rates(i,n))===shown);}
function pearson(a,b,c,d){return (a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));}
const fast=possible(p.rapid,p.resultsRates[0]), reg=possible(p.regular,p.resultsRates[1]);
const q=pearson(fast[0],p.rapid-fast[0],reg[0],p.regular-reg[0]);
const out={
 printed:p,
 partition_closes:p.rapid+p.regular===p.cohort,
 abstract_if_same_rapid_denominator:{compatible_numerators:possible(p.rapid,p.abstractRates[0]),adjacent_raw_percentages:[r(rates(17,19)),r(rates(18,19))]},
 results_same_complete_groups:{rapid_compatible_numerators:fast,regular_compatible_numerators:reg,rapid_unrounded_percent:r(rates(fast[0],p.rapid)),regular_unrounded_percent:r(rates(reg[0],p.regular)),pearson_chi_square:r(q),pearson_rounded2:r(q,2)},
 other_published_group_if_13_of_100:{compatible_remission_numerators:possible(13,p.otherGroupPublishedRemission),illustration_12_over_13:r(rates(12,13))},
 pre_onset_other_signs:{rapid_compatible_numerators:possible(p.rapid,p.rapidOtherPriorSigns),rapid_smallest_positive_percent:r(rates(1,p.rapid)),all_cohort_example_percent:rates(1,p.cohort),rapid_after_onset_16pct_compatible_numerators:possible(p.rapid,16)}
};
if(!out.partition_closes||out.abstract_if_same_rapid_denominator.compatible_numerators.length||String(fast)!=="12"||String(reg)!=="4"||r(q,2)!==p.resultsPearson||out.pre_onset_other_signs.rapid_compatible_numerators.length)throw Error("published aggregate arithmetic changed");
console.log(JSON.stringify(out,null,2));
