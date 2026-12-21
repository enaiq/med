// R244 - exact integer rounding and paper-level aggregate provenance.
const pc=(a,n)=>a/n*100;
const roundUnit=(a,n,places)=>Math.floor((2*(100*10**places)*a+n)/(2*n));
const r=(a,n,d)=>roundUnit(a,n,d)/10**d;
const numberChoices=(n,scaledTarget,places)=>Array.from({length:n+1},(_,i)=>i).filter(k=>roundUnit(k,n,places)===scaledTarget);
const doi7='10.4103/aian.AIAN_368_18',doi26='10.4103/aian.aian_368_18';
const y={
 tianjin:{
  total_identity:18+17,
  other_diagnosis:{cases:2,reported_n:17,reported_pct:18.8,computed_pct:pc(2,17),nearest_tenth:r(2,17,1),allowed_counts_at_other_n17:numberChoices(17,188,1),denominator_if_count_2_tenth_18_8_open_closed:[4000/377,4000/375]},
  controls:{other_3_17_pct:r(3,17,1),other_1_17_pct:r(1,17,1),ths_17_18_pct:r(17,18,1),ths_3_18_pct:r(3,18,1)}
 },
 review_kim:{table_n:91,actual_ref9_public_abstract_n:11,delta:91-11,other_article_n:91,other_article_relapses:25,other_article_raw_percent:pc(25,91),other_at_table_precision:r(25,91,0)},
 review_arthur:{ref7_printed_doi:doi7,ref26_printed_doi:doi26,normalized_same_doi:doi7.toLowerCase()===doi26.toLowerCase(),enrolled:44,recurrence_denominator:37,denominator_gap:44-37,relapses:18,observed_pct:pc(18,37),all_enrolled_counterfactual_pct:pc(18,44),all_enrolled_at_table_precision:r(18,44,0),gap_pp:pc(18,37)-pc(18,44)}
};
if(y.tianjin.other_diagnosis.allowed_counts_at_other_n17.length||y.tianjin.other_diagnosis.nearest_tenth!==11.8||y.review_kim.other_at_table_precision!==27||y.review_arthur.all_enrolled_at_table_precision!==41||!y.review_arthur.normalized_same_doi)throw Error('check');
console.log(JSON.stringify(y,null,2));
