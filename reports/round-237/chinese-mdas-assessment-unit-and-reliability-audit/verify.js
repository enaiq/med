// Node.js 18+。只读本目录的正式公开聚合。
"use strict";
const fs=require("node:fs"),p=require("node:path");
const I=JSON.parse(fs.readFileSync(p.join(__dirname,"inputs.json"),"utf8"));
const S=I.shanghai,Y=I.xinjiang_application, B=I.formal_2016_bibliography;
const r=(z,dp=9)=>Number(z.toFixed(dp));
const must=(ok,msg)=>{if(!ok)throw Error(msg);};
const som=a=>a.reduce((u,v)=>u+v,0);
const all=s=>{
 const {TP:tp,TN:tn,FP:fp,FN:fn}=s,n=som(Object.values(s)),po=(tp+tn)/n,
 pe=((tp+fn)*(tp+fp)+(tn+fp)*(tn+fn))/(n*n);
 return {n,Se:r(tp/(tp+fn)),Sp:r(tn/(tn+fp)),PPV:r(tp/(tp+fp)),NPV:r(tn/(tn+fn)),
         accuracy_percent:r(100*po),Kappa:r((po-pe)/(1-pe))};
};
const roundingWindow=(a,d)=>[a-.5*10**(-d),a+.5*10**(-d)];
function poss(n,target,d){
 const w=roundingWindow(target,d).map(u=>u*n);
 const v=Array.from({length:n+1},(_,i)=>i).filter(i=>i>=w[0]-1e-12&&i<=w[1]+1e-12);
 return {denominator:n,reported_rate:target,count_window:w.map(u=>r(u)),compatible_integer_numerators:v};
}
const E=S.table_3,T=E.cells,V=all(T),R=S.ROC_text_caption,D=S.rate_decimal_places;
const observedPos=T.TP+T.FN,observedNeg=T.TN+T.FP;
const pt=S.CAM_positive_at_least_once,nt=S.participants-pt;
const visit={Se:poss(observedPos,R.reported_Se,D),Sp:poss(observedNeg,R.reported_Sp,D)};
const people={Se:poss(pt,R.reported_Se,D),Sp:poss(nt,R.reported_Sp,D)};
must(V.n===S.participants*S.CAM_days_labelled.length&&observedPos===som(S.CAM_positive_by_day)
 &&observedNeg===som(S.CAM_positive_by_day.map(a=>S.participants-a)),"assessment counts");
must(r(V.Se,D)===E.reported_Se&&r(V.Sp,D)===E.reported_Sp&&r(V.PPV,D)===E.reported_PPV
 &&r(V.NPV,D)===E.reported_NPV&&r(V.Kappa,D)===E.reported_kappa&&r(V.accuracy_percent,1)===E.reported_accuracy_percent,
 "printed Table 3 positive control");
must(S.printed_MDAS_threshold===R.printed_threshold,"same printed cutoff label");
must(visit.Se.compatible_integer_numerators.length===0&&visit.Sp.compatible_integer_numerators.length===0,"caption rates and Table 3 margins");
must(people.Se.compatible_integer_numerators.length===1&&people.Se.compatible_integer_numerators[0]===19
 &&people.Sp.compatible_integer_numerators.length===1&&people.Sp.compatible_integer_numerators[0]===60,"conditional participant denominator");
const A=S.leave_one_out_alpha,lo=Math.min(...A.table_column),hi=Math.max(...A.table_column),below=A.table_column.filter(x=>x<A.text_range[0]);
must(lo===.890&&hi===.913&&below.length===3&&hi===A.text_range[1],"printed leave-one-out alpha range");
must(B.Wu_doi===Y.chinese_validation_distinct_doi&&Y.published_english_label.toLowerCase()!==B.english_name_for_Wu_article.toLowerCase(),"reference and printed name texts");
const n62=r(100*Y.reported_delirium_count/Y.n);
must(r(n62,1)===Y.reported_delirium_percent_one_decimal,"reported ancillary count controls");
const result={
 "shanghai_table_3":{"CAM_positive":observedPos,"CAM_negative":observedNeg,
 "full_three_day_grid_cells":S.participants*S.CAM_days_labelled.length,"CAM_total_positives_summed_across_days":som(S.CAM_positive_by_day),
 "CAM_at_least_one_person_n":pt,"CAM_no_recorded_positive_person_n":nt,"table_metrics":V},
 "caption_rates":{"under_table3_margins":visit,"under_conditional_21_61_person_margins":people},
 "alpha":{"printed_prose_range":A.text_range,"actual_printed_column_range":[lo,hi],"printed_values_below_prose_lower_limit":below,
 "minimum_gap":r(A.text_range[0]-lo)},
 "xinjiang":{"published_english_label":Y.published_english_label,"2016_reference_english_label":B.english_name_for_Wu_article,
 "adult_n":Y.n,"descriptive_delirium_fraction_percent":n62}
};
console.log(JSON.stringify(result,null,2));
