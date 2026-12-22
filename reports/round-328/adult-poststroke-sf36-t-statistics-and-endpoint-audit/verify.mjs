// 原刊汇总输入，不构造个体或复制量表。
const rows=[
["生理功能",57.29,6.37,42.03,4.16,3.490,"<.001"],
["生理职能",22.16,3.41,18.47,3.05,2.127,".042"],
["身体疼痛",65.71,5.84,57.24,5.19,3.226,".005"],
["总体健康",43.70,5.14,38.92,4.86,2.638,".017"],
["活力",52.63,5.74,49.15,5.28,2.253,".038"],
["社会功能",47.62,5.29,41.59,4.75,3.715,"<.001"],
["情感职能",50.78,5.26,43.16,5.08,2.951,".009"],
["精神健康",56.92,6.15,45.24,5.36,3.674,"<.001"]
];
const ns=[86,51], round=(z,d=8)=>Number(z.toFixed(d)), mh=.005, th=.0005;
const se=(s1,s2)=>[
  Math.sqrt((((ns[0]-1)*s1*s1+(ns[1]-1)*s2*s2)/(ns[0]+ns[1]-2))*(1/ns[0]+1/ns[1])),
  Math.sqrt(s1*s1/ns[0]+s2*s2/ns[1])
];
const rowStats=rows.map(([domain,m1,s1,m2,s2,t,p])=>{
  const del=m1-m2, hi=se(s1+mh,s2+mh), lo=se(s1-mh,s2-mh), cen=se(s1,s2);
  const ci=hi.map((den,i)=>[(del-2*mh)/den,(del+2*mh)/lo[i]]);
  return {domain,published:{groups:[[ns[0],m1,s1],[ns[1],m2,s2]],t,p},
    ordinary_abs_t_center:{pooled:round(del/cen[0]),welch:round(del/cen[1])},
    absolute_t_envelope:{pooled:ci[0].map(v=>round(v)),welch:ci[1].map(v=>round(v))},
    printed_t_envelope_max:round(t+th),both_lower_edges_exceed_printed_t:ci.every(([lb])=>lb>t+th)};
});
const n=308;
const xm=[["social functioning","floor",0,11,30.52],["physical functioning","ceiling",100,85,.32],["bodily pain","floor",0,12,2.92]]
.map(([domain,type,possibleEndpoint,observedExtreme,printedPercentage])=>({domain,type,possibleEndpoint,observedExtreme,printedPercentage,
  integer_compatible_at_n308:Array.from({length:n+1},(_,k)=>k).filter(k=>round(k*100/n,2)===printedPercentage),
  same_distribution_count_by_observed_extreme:0}));
const o={
  shenyang:{group_ns:ns,row_count:rowStats.length,count_both_ordinary_lower_edges_exceed_printed:rowStats.filter(x=>x.both_lower_edges_exceed_printed_t).length,
    rowStats,sex_control:[round(52/86*100,2),round(35/51*100,2)]},
  xiamen:{published_n:n,age_group_counts:[66,90,76,62],age_available:66+90+76+62,age_missing:14,table_3:xm}
};
console.log(JSON.stringify(o,null,2));
