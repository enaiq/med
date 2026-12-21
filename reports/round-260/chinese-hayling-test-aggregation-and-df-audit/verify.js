"use strict";
// Published adult group aggregates only: no person-level scores are generated.
const fs=require("node:fs"), path=require("node:path");
const L=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")).lin;
const round=x=>+x.toFixed(9), eta=(f,a,b)=>a*f/(b+a*f), disp=.0005;
function bounds(f,a,b){
  return [eta(f-disp,a,b),eta(f+disp,a,b)];
}
function checkEta(f,a,b,reported){
  const [l,h]=bounds(f,a,b);
  return {F:f,df:[a,b],eta:round(eta(f,a,b)),eta_rounding_bounds:[round(l),round(h)],eta_reported:reported,eta_compatible:l<=reported+disp&&h>=reported-disp};
}
const plus=(x,y)=>x.map((v,i)=>v+y[i]);
const S=L.sex_table_columns,[a,b]=S.younger,[c,d]=S.older;
const n=a+b+c+d,chi=n*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
const ceilDiv=(a,b)=>(a+b-1n)/b;
function sufficientStats([nn,mm,dd]){
 const n=BigInt(nn),m=BigInt(mm),d=BigInt(dd),z=200n,z2=z*z;
 const lo=ceilDiv(n*(2n*m-1n),z),hi=n*(2n*m+1n)/z;
 const x=[];
 for(let s=lo;s<=hi;++s){
   let qlo=ceilDiv(n*(n-1n)*(2n*d-1n)**2n+s*s*z2,n*z2);
   const qhi=(n*(n-1n)*(2n*d+1n)**2n+s*s*z2)/(n*z2);
   if(qlo%2n!==s%2n)++qlo;
   for(let q=qlo;q<=qhi;q+=2n)x.push([nn,Number(s),Number(q)]);
 }
 return x;
}
const df2=L.n-2;
function rawF(R){
  const candidates=R.rows.map(sufficientStats);
  const x=[];
  for(const [n,s,q] of candidates[0]) for(const [m,t,u] of candidates[1]){
    const within=(q-s*s/n)+(u-t*t/m),between=n*m/(n+m)*(s/n-t/m)**2;
    x.push(between*df2/within);
  }
  return {moment_candidate_counts:candidates.map(cs=>cs.length),ordinary_unweighted_anova_df:[1,df2],
   F_range_passing_necessary_moment_constraints:[round(Math.min(...x)),round(Math.max(...x))],
   F_print_compatibility_count:x.filter(f=>Math.abs(f-R.F)<=disp).length,
   eta_range_with_same_df:[round(eta(Math.min(...x),1,df2)),round(eta(Math.max(...x),1,df2))]};
}
const H=L.hsc_a,M=L.manova,U=M.stat,k=Object.values(M.names_as_counts_by_instrument).reduce((s,x)=>s+x,0);
const [minEta,maxEta]=bounds(U.F,U.df1,U.df2);
const result={
 sex_marginal:{summed_by_age_groups:plus(S.younger,S.older),printed_total:S.printed_total,n_sum:n,pearson_chi_squared_from_age_groups:round(chi),text_print_chi_squared:S.printed_text_chi_squared},
 hsc_part_a:{as_printed_in_text:checkEta(H.F,...H.text_df,H.eta_p_squared),ordinary_complete_two_group_candidate:checkEta(H.F,1,df2,H.eta_p_squared),aggregate_moment_control:rawF(H)},
 hsc_part_b_positive_control:rawF(L.hsc_b),
 overall_manova:{
   stated_count:M.stated_variable_count,explicit_enumeration_count:k,
   at_printed_df:checkEta(U.F,U.df1,U.df2,U.eta_p_squared),
   ordinary_complete_candidate_at_explicit_count:checkEta(U.F,k,L.n-k-1,U.eta_p_squared),
   rank1_wilks_lambda_at_printed_df:round(1-eta(U.F,U.df1,U.df2)),
   rank1_lambda_bounds:[round(1-maxEta),round(1-minEta)],printed_lambda:U.wilks_lambda,
   six_component_positive_control:checkEta(M.control_6_components.F,M.control_6_components.df1,M.control_6_components.df2,M.control_6_components.eta_p_squared)
 }
};
console.log(JSON.stringify(result,null,2));
