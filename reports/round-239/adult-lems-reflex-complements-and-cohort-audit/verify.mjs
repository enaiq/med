// node verify.mjs. All inputs are aggregate publication fields.
const initial={n:69,ages:[[30,60.5,10.1],[15,64.5,12.4],[16,63.7,11.9],[6,52.8,16.7]],
  reflex:[["knee",38,50,76],["Achilles",10,50,80],["biceps",18,50,64]]};
const later={enrolled:105,evaluable:96,qmg:85,subset:53,margin:[20,10],positivePrint:30};
const old=[20,[10,9,1],[10,10]];
const china=[50,[23,20],[[8,15],[0,20]]];
const pct=(a,b)=>+(100*a/b).toFixed(9);
const sum=z=>z.reduce((x,y)=>x+y,0);
const normN=sum(initial.ages.map(z=>z[0]));
const mean=sum(initial.ages.map(([n,m])=>n*m))/normN;
const sd=Math.sqrt(sum(initial.ages.map(([n,m,s])=>(n-1)*s*s+n*(m-mean)**2))/(normN-1));
function choose(n,k){
 if(k<0||k>n)return 0n;
 let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);
 return z;
}
function exact2([[a,b],[c,d]]){
 const total=a+b+c+d,row=a+b,col=a+c;
 const probNum=x=>choose(col,x)*choose(total-col,row-x);
 const threshold=probNum(a);
 let s=0n;
 for(let x=Math.max(0,row+col-total);x<=Math.min(row,col);x++)if(probNum(x)<=threshold)s+=probNum(x);
 return +(Number(s)/Number(choose(total,row))).toFixed(12);
}
const ref=initial.reflex.map(([site,k,n,p])=>({site,k,n,p,same_unit_percent:pct(k,n),
 complement_percent:pct(n-k,n),
 absolute_percentage_point_gap:Math.abs(p-pct(k,n)),printed_matches_count:p===pct(k,n),
 printed_matches_complement:p===pct(n-k,n)}));
const union=[];
for(let x=Math.max(0,sum(later.margin)-later.subset);x<=Math.min(...later.margin);x++)
 union.push({overlap:x,union:sum(later.margin)-x});
const out={reflex_rows:ref,adult_recorded_age:{registry_n:initial.n,age_n:normN,
 weighted_mean:+mean.toFixed(9),pooled_sample_sd:+sd.toFixed(9)},
 linked_registry:{enrolled:later.enrolled,evaluable:later.evaluable,qmg_availability_percent:pct(later.qmg,later.evaluable),
 conditional_set:later.subset,printed_n:later.positivePrint,
 printed_case_count_percent_in_conditional_set:pct(later.positivePrint,later.subset),
 proportion_using_evaluable_denominator:pct(later.positivePrint,later.evaluable),
 possible_unions_from_reported_two_margins:[Math.min(...union.map(x=>x.union)),Math.max(...union.map(x=>x.union))],
 intersections_compatible_with_published_union:union.filter(x=>x.union===later.positivePrint).map(x=>x.overlap)},
 domestic:{first_version_n:old[0],initial_manifestations_total:sum(old[1]),followup_outcomes_total:sum(old[2]),
 later_cohort_n:china[0],later_compared_n:sum(china[1]),outside_reported_two_groups:china[0]-sum(china[1]),
 two_sided_fisher_probability_order:exact2(china[2])}};
if(ref.filter(x=>x.printed_matches_count).length!==1 || ref.filter(x=>x.printed_matches_complement).length!==2 ||
   +mean.toFixed(1)!==61.5 || +sd.toFixed(1)!==11.9 ||
   out.linked_registry.intersections_compatible_with_published_union.join()!=="0" ||
   +out.domestic.two_sided_fisher_probability_order.toFixed(4)!==.0042)throw Error("aggregate check");
console.log(JSON.stringify(out,null,2));
