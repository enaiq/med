// Whole-number threshold and follow-up grid audit. Run: node verify.mjs
// The input is published group numbers only; there are no case-level rows.
function insist(test, msg) { if (!test) throw Error(msg); }

// Nearest printed k-digit fraction scale, half-up; entirely integer arithmetic.
function allowed(num, den, printedInteger, scale) {
  return (2*printedInteger-1)*den <= 2*scale*num &&
    2*scale*num < (2*printedInteger+1)*den;
}
function grid(printed, scale, maxDen, minDen=1) {
  const out=[];
  for(let d=minDen;d<=maxDen;d++) for(let c=0;c<=d;c++)
    if(allowed(c,d,printed,scale)) out.push([c,d]);
  return out;
}
function fixedPool(total, sensitivity, specificity, scale) {
  const out=[];
  for (const [tp,p] of grid(sensitivity,scale,total-1)) {
    const n=total-p;
    for(const [tn] of grid(specificity,scale,n,n)) out.push({p,n,tp,tn});
  }
  return out;
}
function frac(x,n,d=1){return (100*x/n).toFixed(d);}
const beijing = {
  people: {registry_screened:381, enrolled:166, derivation:107, later:59},
  early_favorable_in_both_groups:95,
  derivation: fixedPool(107,761,869,1000),
  later: fixedPool(59,720,794,1000),
  months_favorable: [[1,95,166,"57.2"],[6,89,113,"78.8"],
    [12,96,113,"85.9"],[24,85,93,"91.4"],[36,80,88,"90.9"],[48,72,78,"92.3"]]
      .map(([month,observed,total,caption])=>({month,observed,total,ratio_percent:frac(observed,total),caption})),
  caption_12_month_859_numerators_given_113:grid(859,1000,113,113),
  caption_12_month_859_denominators_given_96_up_to_166:grid(859,1000,166).filter(x=>x[0]===96).map(x=>x[1])
};
insist(beijing.derivation.length===1 && beijing.later.length===1,"Unique static split matrices");
const [d]=beijing.derivation, [l]=beijing.later;
insist(d.p===46 && d.tp===35 && d.tn===53 && l.p===25 && l.tp===18 && l.tn===27,"Threshold groups as expected");
insist(d.n+l.n===95,"Combined favorable outcomes");
beijing.conditional_derivation_events_per_final_parameter=d.p/5;
beijing.follow_up_caption_mismatch_months=beijing.months_favorable.filter(x=>x.ratio_percent!==x.caption).map(x=>x.month);
insist(String(beijing.follow_up_caption_mismatch_months)==="12","Only reported 12 month difference");
insist(beijing.caption_12_month_859_numerators_given_113.length===0 &&
  beijing.caption_12_month_859_denominators_given_96_up_to_166.length===0,"Caption one field held fixed");

const fujian = {
  full_groups_positive_unfavorable_and_negative_favorable:[33,48],
  positive_sensitivity_printed_reported_percent:"83.87", negative_specificity_printed_reported_percent:"88.37",
  all_results_at_published_full_denominators:[grid(8387,10000,33,33),grid(8837,10000,48,48)],
  complete_candidate_rate_fractions:[grid(8387,10000,33),grid(8837,10000,48)],
  reversing_positive_negative_under_available_n:[grid(8387,10000,48),grid(8837,10000,33)]
};
insist(JSON.stringify(fujian.complete_candidate_rate_fractions)==="[[[26,31]],[[38,43]]]","Unfavorable as positive");
insist(fujian.all_results_at_published_full_denominators.every(x=>x.length===0),"Full denominators");
insist(fujian.reversing_positive_negative_under_available_n[1].length===0,"Reverse positive labels");
fujian.candidate_total=fujian.complete_candidate_rate_fractions.reduce((s,x)=>s+x[0][1],0);

const followup = {
  abstract_follow_up_classes_unfavorable_and_favorable:[21,78],
  rates_with_fixed_abstract_denominators:[grid(684,1000,21,21),grid(934,1000,78,78)],
  candidate_sensitivity:grid(684,1000,21),candidate_specificity:grid(934,1000,78),
  reported_HL:{chi_square:3.283, df:8, p:0.915}
};
const h=followup.reported_HL.chi_square/2;
followup.recomputed_ordinary_chi_square_right_tail=Math.exp(-h)*(1+h+h*h/2+h*h*h/6);
followup.possible_fixed_evaluation_totals=followup.candidate_sensitivity.flatMap(p=>followup.candidate_specificity.map(n=>p[1]+n[1]));
insist(String(followup.possible_fixed_evaluation_totals)==="80,95","Candidate totals");
insist(followup.recomputed_ordinary_chi_square_right_tail.toFixed(3)==="0.915","Calibration control");
const neos = {registry:"NCT02443350", suspected:364, analyzed:111,
  one_year_favorable:87, one_year_unfavorable:24,
  direct_fractions:[frac(87,111),frac(24,111)]};
console.log(JSON.stringify({beijing,fujian,followup,neos},null,2));
