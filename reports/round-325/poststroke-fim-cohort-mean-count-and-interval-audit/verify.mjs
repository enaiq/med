// 原刊组级数，结果写入 stdout；无需输入文件。
const rnd = (x,d=8) => Number(x.toFixed(d));
const weighted = (cells) => cells.reduce((s,[n,m])=>s+n*m,0) / cells.reduce((s,[n])=>s+n,0);
const table3 = [[26,60.08],[21,55.02]];
const table6 = [[16,58.32],[31,51.23]];
const a=weighted(table3), b=weighted(table6), e=.005;
const pooled = Math.sqrt((((16-1)*10.43**2+(31-1)*8.56**2)/(16+31-2))*(1/16+1/31));
const groups = (cells,n) => ({
  published_group_n:n,
  published_counts:cells,
  sum:cells.reduce((a,b)=>a+b,0),
  sum_minus_header:cells.reduce((a,b)=>a+b,0)-n,
  percentage_using_header:cells.map(c=>rnd(c*100/n))
});
const out = {
  n_shan_county:47, tables_3_and_6:{table3,table6},
  conditional_weighted_admission_fim:{
    table3:rnd(a),table6:rnd(b),difference:rnd(a-b),
    table3_rounding_envelope:[rnd(a-e),rnd(a+e)],
    table6_rounding_envelope:[rnd(b-e),rnd(b+e)],
    conservative_minimum_difference:rnd(a-b-2*e)
  },
  shan_county_table6_ordinary_pooled_t:{printed:2.50,recomputed_abs:rnd((58.32-51.23)/pooled)},
  kowloon_table1_admission_fim_motor_groups:{
    home:{...groups([61,122,171],304),published_percentages:[20.1,40.1,39.8]},
    other_destinations:{...groups([126,83,49],258),published_percentages:[48.8,32.2,19.0]},
    destination_headers_sum:304+258
  },
  kowloon_admission_fim_adjusted_ci:{
    published_or:0.97,
    prose_order:[0.96,0.82],
    table4_order:[0.96,0.98],
    table4_second_endpoint_minus_prose:rnd(.98-.82)
  }
};
console.log(JSON.stringify(out,null,2));
