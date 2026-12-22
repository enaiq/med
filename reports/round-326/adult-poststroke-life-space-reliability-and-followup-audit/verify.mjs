// 公布的刊面输入与普通 Friedman / Kendall 对照；无外部数据。
const initial=286, attrition=38, completed=248, without_observations=6, sensitivity=280;
const waves=4, Q=55.31;
const table_lsa={
  month_9:{median:81,letter:"c"},
  month_12:{median:81,letter:"b"}
};
const o={
  prior_c_lsa:{
    lv_previously_reported_coefficient:{value:.76,label:"Cronbach alpha"},
    ji_author_abstract:{value:.76,label:"test-retest reliability",community_n:100,age_label:">65"},
    matched_numeric_value:true,
    present_sample_alpha:[.769,.742,.739,.651]
  },
  participant_counts:{initial,attrition,completed,closure:initial-attrition,
    without_observations,sensitivity,sensitivity_closure:initial-without_observations},
  table_3_lsa:{
    ...table_lsa,
    month_12_minus_month_9_printed_medians:table_lsa.month_12.median-table_lsa.month_9.median,
    disjoint_printed_letters:!Array.from(table_lsa.month_9.letter).some(c=>table_lsa.month_12.letter.includes(c)),
    wave_count:waves,
    df:waves-1,
    friedman_chi_square:Q,
    recomputed_kendall_W:Number((Q/(completed*(waves-1))).toFixed(8)),
    published_kendall_W:.07
  }
};
console.log(JSON.stringify(o,null,2));
