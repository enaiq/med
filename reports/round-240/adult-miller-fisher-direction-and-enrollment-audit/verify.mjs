// node verify.mjs; only documented aggregate cells.
const data=[
 {label:"dysesthesia complete versus incomplete",a:[2,15],b:[24,52],published:.019},
 {label:"complete ophthalmoplegia female versus male",a:[7,21],b:[8,46],published:.129},
 {label:"male proportion rural versus urban",a:[26,36],b:[24,36],published:.609}
];
function choose(n,k){if(k<0||k>n)return 0n;let q=1n;for(let i=1;i<=k;i++)q=q*BigInt(n-i+1)/BigInt(i);return q;}
function exact([[a,n],[b,m]]){
 const col=a+b;
 const w=x=>choose(col,x)*choose(n+m-col,n-x),normalizer=choose(n+m,n);
 const th=w(a);let l=0n,h=0n,d=0n;
 for(let x=Math.max(0,n+col-n-m);x<=Math.min(n,col);x++){
   const y=w(x);if(x<=a)l+=y;if(x>=a)h+=y;if(y<=th)d+=y;
 }
 return [l,h,d].map(x=>Number(x)/Number(normalizer));
}
function erfc(x){
 let term=x,q=term;for(let i=1;i<=100;i++){term*=-(x*x)/i;q+=term/(2*i+1);}
 return 1-2*q/Math.sqrt(Math.PI);
}
function pearson([[a,n],[b,m]]){
 const chi=(n+m)*(a*m-b*n)**2/(n*m*(a+b)*(n+m-a-b));
 return {chi,tail:erfc(Math.sqrt(chi/2))};
}
const rnd=(z,n=9)=>+z.toFixed(n);
const pairs=data.map(x=>{
 const [l,h,t]=exact([x.a,x.b]);
 const pc=pearson([x.a,x.b]);
 const diff=x.a[0]/x.a[1]-x.b[0]/x.b[1],seenSide=diff<0?l:h;
 return {label:x.label,published:x.published,
  percentage_point_difference:rnd(100*diff),pearson_chisq:rnd(pc.chi),pearson_two_sided:rnd(pc.tail),
  fisher_lower_tail:rnd(l),fisher_upper_tail:rnd(h),fisher_probability_order_two_sided:rnd(t),
  observed_direction_tail:rnd(seenSide),
  matchesP_pearson_at_three_decimals:+pc.tail.toFixed(3)===x.published,
  matchesP_observed_direction_exact_at_three_decimals:+seenSide.toFixed(3)===x.published};
});
const sums=(n,p)=>Array.from({length:121*n},(_,i)=>i).filter(k=>200*k >= n*(2*p-1)&&200*k < n*(2*p+1));
const ag=[sums(36,4689),sums(36,4794)];
const adultAge={derived_from_two_printed_means:47.415,
 weighted_nearest_area_means_bin:[47.410,47.420],
 integer_year_total_rural:ag[0],integer_year_total_urban:ag[1],
 integer_year_total_abstract_47_72:sums(72,4772),integer_year_total_results_47_42:sums(72,4742),
 grand_integer_year_mean:rnd((ag[0][0]+ag[1][0])/72),rural_female_10_36_percent:rnd(100*10/36)};
const lineage={screened_over_registry_percent:rnd(100*125/1056),included_over_screened_percent:rnd(100*72/125),
 included_over_registry_percent:rnd(100*72/1056),bins_with_eye_subclass:15+52,overall_adult:72};
if(pairs.filter(x=>x.matchesP_observed_direction_exact_at_three_decimals).length!==2||
 pairs.filter(x=>x.matchesP_pearson_at_three_decimals).length!==1||
 adultAge.integer_year_total_results_47_42[0]!==ag[0][0]+ag[1][0]||
 adultAge.integer_year_total_abstract_47_72[0]===ag[0][0]+ag[1][0])throw Error("Aggregate check failed");
console.log(JSON.stringify({pairs,adultAge,lineage},null,2));
