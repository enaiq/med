"use strict";
const fs=require("node:fs"), path=require("node:path");
const I=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {n,published_reference_counts_at_23_24:ref}=I.study;
const rounded=(num,den,unit)=>Math.floor((2*num*unit+den)/(2*den));
const closed=(num,den,unit,label)=> 2*Math.abs(num*unit-label*den)<=den;
function enumerate(row,isClosed=false,sp=row.specificity_tenth_percent,fixedP=null) {
  const at=(a,b,k,u)=> isClosed?closed(a,b,k,u):rounded(a,b,k)===u;
  const out=[];
  for(let p=1;p<n;p++){
    if(fixedP!==null && p!==fixedP)continue;
    const m=n-p;
    for(let tp=0;tp<=p;tp++)if(at(tp,p,100,row.sensitivity_percent))
      for(let tn=0;tn<=m;tn++)if(at(tn,m,1000,sp))
        out.push({p,m,tp,tn,idx_positive:tp+m-tn,
          agreement_tenth_percent:rounded(tp+tn,n,1000)});
  }
  return out;
}
const anchor=I.rows.find(r=>r.reference==="24/25"&&r.index==="17/18");
const grid=enumerate(anchor), inclusiveGrid=enumerate(anchor,true);
if(grid.length!==1||inclusiveGrid.length!==1)throw Error("anchor not unique");
const rows=I.rows.map(r=>{
 const p=r.reference==="24/25"?grid[0].p:ref.positive;
 const fits=enumerate(r,false,r.specificity_tenth_percent,p);
 if(fits.length!==1)throw Error("reference control not unique");
 const x=fits[0];
 const byAccuracy=Array.from({length:n+1},(_,i)=>i).filter(v=>rounded(v,n,1000)===r.agreement_tenth_percent);
 return {reference:r.reference,index:r.index,printed:r,counts_consistent_with_sensitivity_and_specificity:x,
   printed_accuracy_implied_correct_counts:byAccuracy,regular_accuracy_compatible:byAccuracy.includes(x.tp+x.tn),
   printed_true_negative_rate_integer_candidates:Array.from({length:x.m+1},(_,i)=>i).filter(k=>rounded(k,x.m,1000)===r.true_negative_tenth_percent)};
});
const idx=rows.slice(0,3).map((r,i)=>{const x=r.counts_consistent_with_sensitivity_and_specificity.idx_positive;
  if(x!==rows[i+3].counts_consistent_with_sensitivity_and_specificity.idx_positive)throw Error("index margin mismatch");
  return {cutoff:r.index,common:x};
});
const spRow=rows.find(r=>r.reference==="23/24"&&r.index==="17/18");
const v=spRow.printed.true_negative_tenth_percent;
const m=spRow.counts_consistent_with_sensitivity_and_specificity.m;
const absAcc=I.study.abstract_printed_correct_classification_percent_23_24_at_index_17_18;
const allCounts=Array.from({length:n+1},(_,i)=>i).filter(k=>rounded(k,n,100)===absAcc);
const out={n,
 abstract_correct_classification_percent:absAcc,
 abstract_correct_count_window:{lower:(2*absAcc-1)*n/200,upper:(2*absAcc+1)*n/200},
 abstract_correct_count_candidates:allCounts,
 body_correct_count_for_23_24_index_17_18:I.study.published_correct_23_24_at_index_17_18,
 anchor_counts_nearest:grid,anchor_counts_inclusive_rounding_boundaries:inclusiveGrid,
 unique_anchor_same_under_closed_boundaries:JSON.stringify(grid)===JSON.stringify(inclusiveGrid),
 rows,shared_index_positive_counts_at_each_cutoff:idx,
 ordinary_agreement_matches:rows.filter(r=>r.regular_accuracy_compatible).length,
 displayed_87_7_implied_tn_interval_66:{lower:(2*v-1)*m/2000,upper:(2*v+1)*m/2000},
 difference_in_correct_counts_at_24_25_index_17_18:rows[1].printed_accuracy_implied_correct_counts[0]-grid[0].tp-grid[0].tn,
 difference_in_percentage_points:200/n};
if(allCounts.length!==0 || out.ordinary_agreement_matches!==5 || out.difference_in_correct_counts_at_24_25_index_17_18!==2 || spRow.printed_true_negative_rate_integer_candidates.length!==0)throw Error("aggregate checkpoints");
console.log(JSON.stringify(out,null,2));
