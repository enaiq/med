"use strict";
// Printed aggregates only, in the order adenocarcinoma, transitional/urothelial, squamous.
const order=["adenocarcinoma","transitional_or_urothelial","squamous"];
const a={total:2065,n:[103,1603,245],other:114,printedTenth:[50,776,119],years:[1988,2006]};
const b={total:250,n:[29,134,87],pooled:419,female:169,printedTenth:[116,536,348],years:[2004,2010]};
const review=[[5,11.6],[53.6,78],[12,34.8]];
const assert=(x,m)=>{if(!x)throw new Error(m);};
const nearest=(numerator,denominator,unit)=>Math.floor((2*unit*numerator+denominator)/(2*denominator));
const sum=s=>s.reduce((a,b)=>a+b,0);
assert(sum(a.n)+a.other===a.total,"Rabbani category totals");
assert(sum(b.n)===b.total&&b.total+b.female===b.pooled,"Aleksic denominators");
const rows=order.map((name,i)=>{
  const ra=nearest(a.n[i],a.total,100);
  const rb=nearest(b.n[i],b.total,1000)/10;
  assert(nearest(a.n[i],a.total,1000)===a.printedTenth[i],"Rabbani one-decimal percentage");
  assert(nearest(b.n[i],b.total,1000)===b.printedTenth[i],"Aleksic one-decimal percentage");
  const endpoints=[Math.min(ra,rb),Math.max(ra,rb)];
  assert(endpoints.every((x,j)=>x===review[i][j]),"review range matches split source roles");
  return {histology:name,printed_review_range:review[i],
    Rabbani_20:{numerator:a.n[i],denominator:a.total,percent:100*a.n[i]/a.total,
       printed_percent:a.printedTenth[i]/10,whole_percent:ra},
    Aleksic_21_male:{numerator:b.n[i],denominator:b.total,percent:rb}};
});
assert(nearest(a.other,a.total,1000)===55,"Rabbani other category positive control");
const windowOverlap=[Math.max(a.years[0],b.years[0]),Math.min(a.years[1],b.years[1])];
console.log(JSON.stringify({rows,other_Rabbani:{count:a.other,total:a.total,printed_percent:5.5},
  Aleksic_pooled:{men:b.total,women:b.female,all:b.pooled},
  published_time_windows_overlap_years:windowOverlap},null,2));
