// Run: node verify.mjs. Inputs are published group counts and printed summaries.
const enrolled=314,n=293, classes=[197,60,36], printed=[.274,.336,.189];
const c0=430.037,c1=336.152,D=93.885, precision=6;
const fixed=(x,m=precision)=>Number(x.toFixed(m));
const s=(a)=>a.reduce((x,y)=>x+y,0);
const lr=(a,b)=>a-b;
const pseudo=(a,b,N)=>{
  const d=lr(a,b), cs=-Math.expm1(-d/N);
  return [cs,cs/(-Math.expm1(-a/N)),d/a];
};
const fit=(a,b)=>{
  const R2=pseudo(a,b,n);
  return {minus_two_log_likelihood:[fixed(a),fixed(b)],
    likelihood_ratio_difference:fixed(lr(a,b)),
    r2:R2.map(v=>fixed(v)),
    r2_rounds_to_print:R2.map((v,j)=>fixed(v,3)===printed[j])};
};
const ordinaryIntercept=-2*s(classes.map(x=>x*Math.log(x/n)));
const control=classes.map(x=>fixed(100*x/n,2));
console.log(JSON.stringify({
 n,enrolled,trajectory_counts:classes,trajectory_count_sum:s(classes),trajectory_percents:control,
 pseudo_r2_order:["Cox-Snell","Nagelkerke","McFadden_unadjusted"],
 published:{minus_two_log_likelihood:[c0,c1],lr:D,pseudo_r2:printed},
 ordinary_from_printed_likelihoods:fit(c0,c1),
 ordinary_from_class_margins_and_printed_lr:fit(ordinaryIntercept,ordinaryIntercept-D),
 common_additive_difference_on_minus_two_log_likelihood:[
   fixed(ordinaryIntercept-c0),fixed((ordinaryIntercept-D)-c1)]
},null,2));
