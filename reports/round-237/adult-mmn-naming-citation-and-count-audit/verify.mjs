// Ordinary aggregate arithmetic only. Run: node verify.mjs
const uk={submitted:167,excluded:72,analyzed:95,criteria:[69,10,15,1],
  definiteLabel:70, discussion:72.6, locationCount:165, publishedMean:1700, delay:51};
const cats={identified:97,included:88,first:[22,18,14,4,28,2],definiteLabel:71};
const asPct=(a,b,d=6)=>+(100*a/b).toFixed(d);
function sum(a){return a.reduce((i,j)=>i+j,0);}
function nearestFits(total,n,scaledPrint){
  return 1000*total >= (scaledPrint-5)*n && 1000*total < (scaledPrint+5)*n;
}
const sameN=IntegerRange(0,475).filter(k=>nearestFits(k,uk.analyzed,uk.publishedMean));
const sameTotal=IntegerRange(1,uk.submitted).filter(n=>nearestFits(uk.locationCount,n,uk.publishedMean));
function IntegerRange(lo,hi){return Array.from({length:hi-lo+1},(_,i)=>lo+i);}
const symptom=[sum(cats.first.slice(0,3)),sum(cats.first.slice(4,6)),cats.first[3]];
const out={
  dom_reference:{attribution_key:"Pestronk et al.",ref1_first_author:"Parry",same_authorship:false,
    adjacent_prevalence_agrees:[0.3,3]},
  uk_sample:{n_from_flow:uk.submitted-uk.excluded,n_from_categories:sum(uk.criteria),
    table2_definite_label_percent:asPct(uk.definiteLabel,uk.analyzed), table3_definite_diagnosis_percent:asPct(uk.criteria[0],uk.analyzed),
    table3_matches_discussion_at_one_decimal:asPct(uk.criteria[0],uk.analyzed,1)===uk.discussion,
    integer_sum_bin:[(uk.publishedMean-5)*uk.analyzed/1000,(uk.publishedMean+5)*uk.analyzed/1000],
    compatible_integer_sums:sameN,location_total_divided_by_95:+(uk.locationCount/uk.analyzed).toFixed(8),
    possible_equal_weight_denominators_for_total165_up_to_submitted:sameTotal,
    delay_at_least_one_year_percent:asPct(uk.delay,uk.analyzed)},
  nl_adult_sample:{recruited_percent:asPct(cats.included,cats.identified),
    definite_label_percent:asPct(cats.definiteLabel,cats.included),first_manifestation_counts:symptom,
    first_manifestation_percent:symptom.map(x=>asPct(x,cats.included))}
};
if(sum(symptom)!==cats.included || out.uk_sample.n_from_flow!==uk.analyzed ||
  out.uk_sample.n_from_categories!==uk.analyzed || sameN.length!==0 ||
  sameTotal.length!==1 || sameTotal[0]!==97 || !out.uk_sample.table3_matches_discussion_at_one_decimal)
  throw new Error("aggregate audit failed");
console.log(JSON.stringify(out,null,2));
