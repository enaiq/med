// Run with Node.js. All arrays below contain published aggregate fields only.
const rows=[
 [2,"MG-ADL",51,[41,65],[10,16],0.360],
 [2,"QMG",41,[30,65],[10,16],0.276],
 [4,"MG-ADL",65,[50,65],[15,16],0.174],
 [4,"QMG",63,[50,65],[13,16],1.000]
];
function choose(n,k){if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
function fisher([a,n],[b,m]){
 const w=a+b;const weight=x=>choose(w,x)*choose(n+m-w,n-x);
 const observed=weight(a);let numerator=0n;
 for(let x=Math.max(0,w-m);x<=Math.min(n,w);x++)if(weight(x)<=observed)numerator+=weight(x);
 return Number(numerator)/Number(choose(n+m,n));
}
const rnd=(x,d=9)=>+x.toFixed(d);
const percentage=(a,b)=>rnd(a*100/b,8);
function window(n,cents){return [n*(2*cents-1)/200,n*(2*cents+1)/200]}
function grid(n,cents,trunc=false){
 const list=[];
 for(let k=0;k<=24*n;k++){
   const lower=trunc?n*cents:n*(2*cents-1),upper=trunc?n*(cents+1):n*(2*cents+1);
   const scaledTotal=(trunc?100:200)*k;
   if(lower<=scaledTotal&&scaledTotal<upper)list.push(k);
 }
 return list;
}
const response=rows.map(([week,measure,published,a,b,p])=>({week,measure,
  published_total:published,reconstructed_total:a[0]+b[0],published_n_fraction_percent:percentage(published,a[1]+b[1]),
  reconstructed_n_fraction_percent:percentage(a[0]+b[0],a[1]+b[1]),
  printed_p:p,fisher_probability_order_two_sided:rnd(fisher(a,b)),same_p_at_3_decimal:+fisher(a,b).toFixed(3)===p}));
const adult={n:9,age_min_max:[60,88],continuation_n:6,continuation_mean:-3.88,
  n6_magnitude_sum_window:window(6,388),
  all_n_1_to_6:Array.from({length:6},(_,i)=>({n:i+1,nearest:grid(i+1,388),toward_zero:grid(i+1,388,true)})),
  n9_magnitude_grids:[1088,744,733,466,277].map(c=>({cents:c,nearest:grid(9,c),toward_zero:grid(9,c,true)}))};
const T=[[-5.50,3.89],[-7.81,4.02]],R=[[-5.50,3.89],[-7.81,4.02]];
const newer={n:2468,generalized_at_onset:839,ocular_at_onset:1629,mild_label:1946,composite_high:522,
  added_pure_ocular_six:123,qmg_groups:[1992,476],raw_q3:6};
newer.reconstructed_raw_ge6=newer.composite_high+newer.added_pure_ocular_six;
newer.reconstructed_raw_ge6_percent=percentage(newer.reconstructed_raw_ge6,newer.n);
newer.composite_high_percent=percentage(newer.composite_high,newer.n);
const sameFields=T.flat().map((x,i)=>x===R.flat()[i]).filter(Boolean).length;
if(adult.all_n_1_to_6.some(x=>x.nearest.length||x.toward_zero.length) ||
   response.filter(x=>x.same_p_at_3_decimal).length!==3 ||
   response.filter(x=>x.published_total!==x.reconstructed_total).length!==1 ||
   newer.mild_label+newer.composite_high!==newer.n || sameFields!==4)
 throw new Error("published aggregate replay changed");
console.log(JSON.stringify({adult,response,identical_printed_change_mean_sd_fields:sameFields,independent_adult_cross_section:newer},null,2));
