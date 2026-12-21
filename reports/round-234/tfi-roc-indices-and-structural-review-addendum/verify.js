// Node.js 18+; 只读同目录已公开集合数字。
"use strict";
const fs=require("node:fs"), path=require("node:path");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const near=(x,y)=>Math.abs(x-y)<1e-10;
const must=(ok,n)=>{if(!ok)throw Error(n);};
const rnd=(x,d=8)=>Number(x.toFixed(d));
const win=(x,d)=>[x-.5*10**(-d),x+.5*10**(-d)];
const its=(x,[lo,hi])=>x>=lo-1e-12 && x<=hi+1e-12;
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const move=(x,s)=>x.map(y=>y+s);
const quant=(x)=>x.map(y=>rnd(y));
const exactRow=(xs,c)=>{const rows=xs.filter(r=>r.cutoff_label===c);must(rows.length===1,"cutoff key");return rows[0];};
const contains=(outer,inner)=>its(inner[0],outer)&&its(inner[1],outer);
const gap=(x,y)=>Math.max(0,y[0]-x[1],x[0]-y[1]);
const p=a.dissertation.reference_table_4_6.positive,n=a.dissertation.reference_table_4_6.negative;
const published=a.published_ROC_decimal_places,jr=a.journal.roc_table_3,dr=a.dissertation.roc_table_4_4;
const crossMatches=jr.reduce((s,r)=>s+["sensitivity_percent","specificity_percent","youden"].filter(k=>r[k]===exactRow(dr,r.cutoff_label)[k]).length,0);
const meanSdMatches=Object.keys(a.journal.total_mean_sd).reduce((s,k)=>s+a.journal.total_mean_sd[k].filter((x,j)=>x===a.dissertation.total_mean_sd[k][j]).length,0);
const classify=(m,x,nd)=>Array.from({length:m+1},(_,i)=>i).filter(i=>its(100*i/m,win(x,nd)));
function fixed(c){
  const r=exactRow(jr,c);
  const t=classify(p,r.sensitivity_percent,published.sensitivity_percent);
  const u=classify(n,r.specificity_percent,published.specificity_percent);
  must(t.length===1&&u.length===1,"single conditional pair");
  const se=t[0]/p,sp=u[0]/n,di=se+sp,j=di-1;
  return {cutoff_label:c,conditional_positive_and_negative_n:[p,n],conditional_TP:t[0],conditional_TN:u[0],conditional_predicted_positive:t[0]+n-u[0],conditional_Se:rnd(se),conditional_Sp:rnd(sp),conditional_J:rnd(j),conditional_DI:rnd(di),rounds_to_printed_J:its(j,win(r.youden,published.youden)),rounds_to_printed_DI:its(di,win(r.diagnostic_index,published.diagnostic_index))};
}
const r75=exactRow(jr,7.5);
const seW=win(r75.sensitivity_percent,published.sensitivity_percent).map(x=>x/100);
const spW=win(r75.specificity_percent,published.specificity_percent).map(x=>x/100);
const jW=win(r75.youden,published.youden),diW=win(r75.diagnostic_index,published.diagnostic_index);
const jFromRates=move(add(seW,spW),-1),jFromDI=move(diW,-1);
const f45=fixed(4.5),f55=fixed(5.5),f75=fixed(7.5);
const cf=a.journal.cfa_table_4,late=a.review.final,early=a.review.university_archived;
const litWindow=win(late.rmsea_in_printed_order[1],late.rmsea_decimals),origWindow=win(cf.rmsea,cf.rmsea_printed_decimals);
const sort=(x)=>x.slice().sort((y,z)=>y-z);
must(p+n===a.journal.n&&a.dissertation.index_table_4_6.positive+a.dissertation.index_table_4_6.negative===a.journal.n,"caption denominators");
must(crossMatches===12&&meanSdMatches===6,"shared printed aggregates");
must(f45.rounds_to_printed_J&&f45.rounds_to_printed_DI&&f55.rounds_to_printed_J&&f55.rounds_to_printed_DI,"positive controls");
must(near(f45.conditional_J,f55.conditional_J)&&f55.conditional_predicted_positive===a.dissertation.index_table_4_6.positive,"threshold closure");
must(gap(jW,jFromRates)>.00349&&gap(jW,jFromDI)>.00999,"separated windows");
must(!f75.rounds_to_printed_J&&!f75.rounds_to_printed_DI&&f75.conditional_TP===59&&f75.conditional_TN===94,"conditional integer arithmetic");
must(contains(litWindow,origWindow)&&Number(cf.rmsea.toFixed(late.rmsea_decimals))===late.rmsea_in_printed_order[1],"published precision lineage");
must(early.cfi.toFixed(2)===late.cfi_in_printed_order[1].toFixed(2)&&cf.cfi===late.cfi_in_printed_order[0]&&early.rmsea===late.rmsea_in_printed_order[0],"endpoint anchors");
must(late.structural_n===2&&early.structural_n===1&&JSON.stringify(late.ratings)===JSON.stringify(early.ratings),"archived and final ratings");
const out={
  "review_exact_print_and_precision":{
    "lin_rmsea":cf.rmsea,"lin_window":quant(origWindow),"review_table_3_lin_endpoint_window":quant(litWindow),
    "lin_entire_print_interval_fits_review_endpoint":contains(litWindow,origWindow),
    "final_table_3_rmsea_in_printed_order":late.rmsea_in_printed_order,
    "archived_spanish_rmsea":early.rmsea,
    "final_cfi_in_printed_order":late.cfi_in_printed_order,"archived_spanish_cfi":early.cfi,
    "structural_study_counts_archived_and_final":[early.structural_n,late.structural_n],
    "ratings_archived_and_final":[early.ratings,late.ratings],
    "conditional_R231_endpoint_substitution_not_a_correction":{
      "printed_range_ascending":sort(late.rmsea_in_printed_order),
      "if_using_R231_value_under_its_conditions":sort([early.rmsea,rnd(a.baseline_R231_conditional_RMSEA.ordinary_same_unscaled_statistic_and_N_minus_one,late.rmsea_decimals)])
    }
  },
  "journal_and_dissertation":{
    "exact_ROC_Se_Sp_J_fields_matched_of_12":crossMatches,
    "exact_tool_total_mean_SD_values_matched_of_6":meanSdMatches,
    "two_print_controls":[f45,f55],
    "cutoff_7_5":{
      "printed_J_window":quant(jW),"printed_DI_window":quant(diW),"rate_wide_J_window":quant(jFromRates),
      "DI_implied_J_window":quant(jFromDI),
      "J_vs_rates_min_separation":rnd(gap(jW,jFromRates)),
      "J_vs_DI_min_separation":rnd(gap(jW,jFromDI)),
      "conditional_same_KCL_margins":f75
    }
  }
};
console.log(JSON.stringify(out,null,2));
