// node verify.mjs > results.json
// Aggregate arithmetic only, on ordinary equal-weight statistics.
const p={screenedMusicians:665,focalHandClinicalGroup:87,printedClinicalGroupPercent:13.1,
 meanDelayYears:2.1,printedSDYears:1.7,rangeYears:[0,38],maximumDisplayedAsInteger:true,
 priorConsultationTotals:[200,218],printedMeanConsultations:[2.3,2.5]};
const r=(x,d=8)=>+x.toFixed(d);
const n=p.focalHandClinicalGroup;
const d=p.rangeYears[1]-p.meanDelayYears;
const minD=p.rangeYears[1]-.5-(p.meanDelayYears+.05);
const sdu=p.printedSDYears+.05;
const o={
  printed:p,
  maximum_equal_weight_analysis_n_if_using_that_group:n,
  single_extreme_at_printed_points:{deviation:r(d),minimum_population_sd:r(d/Math.sqrt(n)),minimum_sample_sd:r(d/Math.sqrt(n-1))},
  single_extreme_under_conservative_rounding:{deviation_lower:r(minD),population_sd_lower:r(minD/Math.sqrt(n)),sample_sd_lower:r(minD/Math.sqrt(n-1)),reported_sd_upper:r(sdu)},
  positive_checks:{focal_hand_group_percentage:r(100*n/p.screenedMusicians),consultation_means_if_same_n:p.priorConsultationTotals.map(x=>r(x/n))}
};
if(o.single_extreme_under_conservative_rounding.population_sd_lower<=sdu||o.single_extreme_under_conservative_rounding.sample_sd_lower<=sdu||r(o.positive_checks.focal_hand_group_percentage,1)!==p.printedClinicalGroupPercent||o.positive_checks.consultation_means_if_same_n.some((x,i)=>r(x,1)!==p.printedMeanConsultations[i]))throw Error("published group arithmetic changed");
console.log(JSON.stringify(o,null,2));
