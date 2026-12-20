'use strict';
const fs=require('node:fs');
const assert=require('node:assert/strict');
const path=require('node:path');
const s=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const k=s.items_analyzed, n=s.published_full_analysis_n;
const deg=k*(k-1)/2;
const half=x=>.5*10**-(x.split('.')[1]?.length??0);
const lower=x=>+x-half(x);
const upper=x=>+x+half(x);
const cleaning=x=>+x.toFixed(12);
const scientific=x=>+x.toPrecision(12);

function gammaLogHalf(p){
  if(p%1!==.5)throw Error('This calculation is for the published odd chi-square df');
  let out=Math.log(Math.PI)/2;
  for(let a=.5;a<p;a++)out+=Math.log(a);
  return out;
}
function chiLowerTail(x,df){
  const a=df/2, y=x/2;
  let term=1/a, sum=term;
  for(let j=1;j<128;j++){
    term*=y/(a+j);
    sum+=term;
    if(term<=sum*1e-17)break;
  }
  return Math.exp(-y+a*Math.log(y)-gammaLogHalf(a)+Math.log(sum));
}
const maxIfCount=upper(s.jointly_printed_sphericity_and_kmo);
const lowerCdf=chiLowerTail(+s.jointly_printed_sphericity_and_kmo,deg);
const upperCdf=chiLowerTail(maxIfCount,deg);
const loSum=s.principal_component_eigenvalues.map(lower).reduce((x,y)=>x+y);
const hiProduct=s.principal_component_eigenvalues.map(upper).reduce((x,y)=>x*y);
const eigLeftMean=(k-loSum)/(k-3);
const maxDet=hiProduct*(eigLeftMean**(k-3));
const factor=n-1-(2*k+5)/6;
const leastChi=-factor*Math.log(maxDet);
const upperPViaChernoff=Math.exp(.5*(deg*Math.log(leastChi/deg)-(leastChi-deg)));
const centerTotal=s.principal_component_eigenvalues.map(Number).reduce((x,y)=>x+y)*100/k;
const statedContrib=s.printed_variance_explained_percent.reduce((x,y)=>x+y);
assert.equal(deg,45);
assert(upperCdf<1e-29);
assert(maxDet<.022);
assert(leastChi>399);
assert(upperPViaChernoff<1e-50);
assert.equal(Math.round(centerTotal),statedContrib);
const res={
  conventional_df:deg,
  treating_078_as_chi_square:{
    printed_stat:+s.jointly_printed_sphericity_and_kmo,
    chi_square_at_top_of_closed_rounding_bin:cleaning(maxIfCount),
    lower_tail_at_printed_stat:scientific(lowerCdf),
    upper_bound_on_lower_tail_over_entire_rounding_bin:scientific(upperCdf),
    right_tail_description:'at least 1 minus the exact lower-tail bound on the closed rounding interval'
  },
  common_correlation_matrix_with_109_complete_cases:{
    minimum_sum_three_eigenvalues:cleaning(loSum),
    maximum_product_three_eigenvalues_conservative:cleaning(hiProduct),
    maximum_remaining_eigenvalues_mean:cleaning(eigLeftMean),
    maximum_determinant_conservative:cleaning(maxDet),
    conventional_bartlett_factor:cleaning(factor),
    chi_square_minimum_conservative:cleaning(leastChi),
    right_tail_chernoff_upper_bound:scientific(upperPViaChernoff)
  },
  positive_control:{
    nominal_unrotated_retained_variance_percent:cleaning(centerTotal),
    sum_of_printed_rotated_percent:statedContrib
  }
};
process.stdout.write(JSON.stringify(res,null,2)+'\n');
