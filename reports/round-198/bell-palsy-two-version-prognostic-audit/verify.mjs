// Published aggregate-only audit. Run offline: node verify.mjs
function requireThat(x,msg){if(!x) throw Error(msg);}
function roundGrid(displayInTenthsPercent,den){
  const xs=[];
  for(let m=0;m<=den;m++){
    if((2*displayInTenthsPercent-1)*den<=2000*m &&
      2000*m<(2*displayInTenthsPercent+1)*den) xs.push(m);
  }
  return xs;
}
const nOnline=95, nIssue=94;
const nWomenOnline=roundGrid(547,nOnline);
const nOver50Online=roundGrid(516,nOnline);
requireThat(nWomenOnline.length===1&&nWomenOnline[0]===52,"Original percentage");
requireThat(nOver50Online.length===1&&nOver50Online[0]===49,"Original age split");
function margins(a,b){
  const m=Math.min(a,b)+Math.min(nOnline-a,nIssue-b);
  return {online:[a,nOnline-a],issue:[b,nIssue-b],max_possible_common_if_same_categories:m,
    min_online_only_if_same_categories:nOnline-m,min_issue_only_if_same_categories:nIssue-m};
}
const version={
  counts:[nOnline,nIssue], female: margins(nWomenOnline[0],48),
  over_50: margins(nOver50Online[0],47),
  issues_age_printed:[["49.30","6.96"],["49.30","6.96"]],
  AUCs_early:[.88,.84,.81],AUCs_issue:[.67,.68,.68],
  ORs_early:[3.9,3.02,.11],ORs_issue:[8.295,9.667,9.094],
  Ps_early:[.018,.047,.006],Ps_issue:[.010,.008,.032],
  published_issue_HB_OR_reciprocal:1/9.094
};
requireThat(version.female.max_possible_common_if_same_categories===91,"Sex margin bound");
requireThat(version.over_50.max_possible_common_if_same_categories===93,"Age split bound");

// Use exact thousandth-unit arithmetic until converting squared values to years^2.
const diffMeanAtMostMilli=10,sdLowerMilli=6955,sdUpperMilli=6965;
const age={
  max_SS_difference_single_row_deleted:nOnline*nIssue*diffMeanAtMostMilli**2/1e6,
  min_SS_difference_if_same_print_and_sample_SD:
    ((nOnline-1)*sdLowerMilli**2-(nIssue-1)*sdUpperMilli**2)/1e6,
  min_SS_difference_if_same_print_and_population_SD:
    (nOnline*sdLowerMilli**2-nIssue*sdUpperMilli**2)/1e6
};
requireThat(age.max_SS_difference_single_row_deleted===.893&&
  age.min_SS_difference_if_same_print_and_sample_SD>35&&
  age.min_SS_difference_if_same_print_and_population_SD>35,"Single deletion is outside both SD windows");
function normalTwoSided(z){
  const x=Math.abs(z)/Math.sqrt(2);
  let f=x,s=x;
  for(let k=1;k<70;k++){f*=-x*x/k;s+=f/(2*k+1);}
  return 1-2*s/Math.sqrt(Math.PI);
}
function choose(a,k){
  if(k<0||k>a) return 0n;
  let x=1n;
  for(let i=1;i<=Math.min(k,a-k);i++)x=x*BigInt(a-i+1)/BigInt(i);
  return x;
}
function stats([name,tp,fp,foundChi,foundP,abstractP,reportedAUC]){
  const p=16,n=78,t=tp+fp,fn=p-tp,tn=n-fp,not=n+p-t;
  const chi=(p+n)*(tp*tn-fp*fn)**2/(p*n*t*not);
  const reference=choose(t,tp)*choose(not,p-tp);
  let exactNumerator=0n;
  for(let x=0;x<=p;x++){
    const pattern=choose(t,x)*choose(not,p-x);
    if(pattern<=reference)exactNumerator+=pattern;
  }
  const roc=(tp/p+tn/n)/2;
  return {name, confusion:[tp,fn,fp,tn], printed_chi:foundChi, printed_p:foundP,
    abstract_p:abstractP, pearson_chi:chi, pearson_two_sided:normalTwoSided(Math.sqrt(chi)),
    fisher_probability_ordered_two_sided:Number(exactNumerator)/Number(choose(p+n,p)),
    auc_if_score_is_only_this_binary_field:roc, reported_trait_auc:reportedAUC};
}
const issue=[
  ["smoking",10,24,5.790,.016,".016",.67],["hypertension",12,30,7.171,.007,".007",.68],
  ["diabetes",13,33,8.057,.005,".005",null],["HB stage III-VI vs II",14,41,6.675,.010,"<.001",.68]
].map(stats);
requireThat(issue.every(x=>x.pearson_chi.toFixed(3)===x.printed_chi.toFixed(3)
  &&x.pearson_two_sided.toFixed(3)===x.printed_p.toFixed(3)),"Table 3 aggregate controls");
const xu={n_total:127,n_poor:11,ordinary_percent_poor:(100*11/127).toFixed(1),
  reported_OR:10.87,reported_CI:[1.20,98.47],reported_p:.034,
  geometric_center:Math.sqrt(1.20*98.47),
  ordinary_Wald_p:normalTwoSided(Math.log(10.87)/(Math.log(98.47/1.20)/(2*1.959963984540054)))};
console.log(JSON.stringify({version,single_deletion_age_SS:age,issue_table3_and_binary_score_roc:issue,xu_independent_outcome_control:xu},null,2));
