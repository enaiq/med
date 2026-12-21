// R248: paper-level published adult aggregates and independent-sample t arithmetic.
const digits=(n,k)=>n.toFixed(k);
const sums=(p)=>Array.from({length:11*(62-24)+1},(_,i)=>11*24+i).filter(x=>digits(x/11,2)===p);
function ordinary({n1,n2,delta,s1,s2}){
 const w=(n1-1)*s1*s1+(n2-1)*s2*s2;
 return {pooled:delta/Math.sqrt(w/(n1+n2-2)*(1/n1+1/n2)),welch:delta/Math.sqrt(s1*s1/n1+s2*s2/n2)};
}
function check(name,m,sd,half,t,p){
 const delta=Math.abs(m[0]-m[1]),a=ordinary({n1:21,n2:39,delta,s1:sd[0],s2:sd[1]});
 const max={pooled:{t:0},welch:{t:0}};
 for(let n1=2;n1<=21;n1++)for(let n2=2;n2<=39;n2++){
  const b=ordinary({n1,n2,delta:delta+2*half,s1:sd[0]-half,s2:sd[1]-half});
  for(const mode of Object.keys(max)){
   if(b[mode]>max[mode].t)max[mode]={t:b[mode],n1,n2};
  }
 }
 return {name,mean:m,sd,print_half_unit:half,t_printed:t,p_printed:p,full_sample:a,over_rounding_and_smaller_n:max};
}
const results={
 yantai:{n:11,results_mean:31.48,discussion_mean:34.18,sd_in_both:11.47,integer_sums_for_results:sums('31.48'),integer_sums_for_discussion:sums('34.18'),reported_follow_up_counts:{resolved:10,decreased:1,total:10+1,resolved_pct:10/11*100}},
 hebei:{group_size_upper:[21,39],t_quantities:[
  check('ADC aggregate', [.4072,.4316],[.0995,.0104],.00005,1.897,.064),
  check('area aggregate', [95.86,100.06],[7.05,21.84],.005,1.967,.055)
 ]}
};
if(results.yantai.integer_sums_for_results.length||results.yantai.integer_sums_for_discussion.join()!=='376'||results.hebei.t_quantities.some(a=>Object.values(a.over_rounding_and_smaller_n).some(b=>b.t>=a.t_printed-.0005)))throw Error('check');
console.log(JSON.stringify(results,null,2));
