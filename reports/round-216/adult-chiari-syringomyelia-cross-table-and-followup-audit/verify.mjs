// R216: reproduction from two journals' aggregate text and synthetic contingency tables.
// Run: node verify.mjs | cmp - results.json
"use strict";
const z95=1.959963984540054, nA=68, nB=90, favourable=116, other=42;
const n=nA+nB;
function tail(z){
 const x=Math.abs(z)/Math.SQRT2;
 let term=x, sum=term;
 for(let k=1;k<=85;k++){term*=-x*x/k;sum+=term/(2*k+1);}
 return Math.max(0,Math.min(1,1-2/Math.sqrt(Math.PI)*sum));
}
function fmt(x,k=9){return Number(x.toFixed(k));}
function prints(x,p,dp=3){return Math.round(x*10**dp)===Math.round(p*10**dp);}
function pearson(a,b,c,d){
 const m=a+b+c+d, x=m*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
 return {stat:fmt(x),p:fmt(tail(Math.sqrt(x)))};
}
function effect(a,b,c,d,dir){
 const theta=dir*Math.log(a*d/(b*c)), se=Math.sqrt(1/a+1/b+1/c+1/d),
 or=Math.exp(theta), ci=[theta-z95*se,theta+z95*se].map(Math.exp), p=tail(theta/se);
 return {theta,se,or,ci,p};
}
const rows=[
 // Label, reported b, SE, P, OR, l/u limits, exposed margin (hypothesis), show candidate cells?
 ["group-A-vs-B",1.163,.407,.004,3.200,1.441,7.107,68,true],
 ["sex",.049,.400,.093,.952,.435,2.085,44,true],
 ["paraesthesia-printed-count",-.204,.373,.585,1.226,.590,2.549,103,false],
 ["paraesthesia-percent-implied",-.204,.373,.585,1.226,.590,2.549,96,true],
 ["cough-related-headache",.197,.395,.617,.821,.379,1.780,50,false],
 ["non-cough-headache",1.458,1.061,.169,.233,.029,1.861,12,false],
 ["motor-dysfunction",-.713,.381,.061,2.040,.968,4.301,46,false],
];
const ciRows=[
 ...rows.filter(r=>r[0]!=="paraesthesia-printed-count"),
 ["net-flow",1.758,4.108,.669,5.799,.002,18.126,0,false],
 ["age-unadjusted",-.044,.019,.018,.957,.923,.993,0,false],
 ["age-adjusted",-.052,.023,.021,.949,.907,.992,0,false],
 ["cerebellar-signs-adjusted",-1.597,.795,.044,.203,.043,.961,0,false]
];
function waldPbox(b,s){
 const abs=Math.abs(b);
 return [tail((abs+.0005)/(s-.0005)),tail((abs-.0005)/(s+.0005))].map(x=>fmt(x));
}
function solveCoef(row,sign){
 const [k,b,s,_,o,l,u]=row, h=.0005, logs=(v)=>[Math.log(v-h),Math.log(v+h)];
 const t=logs(o), ll=logs(l), uu=logs(u), th=sign*b;
 // Each tuple is a linear inequality a*theta+c*se <= d.
 const hs=[
  [1,0,Math.min(th+h,t[1])],[-1,0,-Math.max(th-h,t[0])],[0,1,s+h],[0,-1,-(s-h)],
  [1,-z95,ll[1]],[-1,z95,-ll[0]],[1,z95,uu[1]],[-1,-z95,-uu[0]]
 ];
 const vertices=[];
 for(let i=0;i<hs.length;i++)for(let j=i+1;j<hs.length;j++){
  const [a,b,c]=hs[i],[d,e,f]=hs[j],det=a*e-b*d;
  if(!det)continue;
  const x=(c*e-b*f)/det,y=(a*f-c*d)/det;
  if(hs.every(([g,h,v])=>g*x+h*y<=v+2e-14))vertices.push([x,y]);
 }
 if(!vertices.length)return {closed_match:false,interior:false};
 const c=vertices.reduce(([x,y],[a,b])=>[x+a/vertices.length,y+b/vertices.length],[0,0]);
 return {closed_match:true,interior:hs.every(([x,y,v])=>x*c[0]+y*c[1]<v-2e-14)};
}
function tableCandidates(row){
 const [k,b,se,p,or,l,u,m,show]=row, orMatches=[], full=[];
 for(let a=1;a<m;a++){const neg=m-a,c=favourable-a,d=other-neg;
  if(c<=0||d<=0)continue;
  for(const direction of [1,-1]){
    const t=effect(a,neg,c,d,direction);
    if(!prints(t.or,or))continue;
    orMatches.push(direction);
    if([prints(t.se,se),prints(t.ci[0],l),prints(t.ci[1],u),prints(Math.abs(t.theta),Math.abs(b))].every(Boolean)){
     const item={
       direction_vs_first_label:direction, ordinary_b:fmt(t.theta), se:fmt(t.se), p:fmt(t.p), p_rounds_to_print:prints(t.p,p),
       or:fmt(t.or), ci:t.ci.map(x=>fmt(x)), sign_compatible_with_b:Math.sign(t.theta)===Math.sign(b)
     };
     if(show)item.synthetic_aggregate_contingency=[a,neg,c,d];
     full.push(item);
    }
  }
 }
 return {label:k, investigated_margin:m, or_match_count:orMatches.length, all_except_p_match_count:full.length, full};
}
const pRows=rows.map(tableCandidates);
const candidatePre=Array.from({length:91},(_,k)=>k).filter(k=>prints(100*k/nB,56.7,1));
const candidateForP=Array.from({length:91},(_,k)=>k).filter(k=>prints(pearson(45,23,k,90-k).p,.225,3));
const possibleDWith12=Array.from({length:147},(_,i)=>i+12).filter(d=>prints(1200/d,24.1,1));
const totalOlder=182,n1=81,n2=101,m1=22.23,m2=23.52,c1=13.78,c2=13.19,s1=1.67,s2=1.98;
const ft=(n1*m1+n2*m2)/totalOlder, C=(n1*c1+n2*c2)/totalOlder;
const SD=Math.sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2+n1*(c1-C)**2+n2*(c2-C)**2)/(totalOlder-1));
const result={
 cohort:{year_2023_ordo:"10.3389/fneur.2023.1274971", nA,nB,n,favourable,other},
 table2:{
  baseline_group_A:45, baseline_group_B_printed_count:58, baseline_group_B_printed_percent:56.7,  manuscript_p:.225,
  percent_implied_B_numerators:candidatePre, pearson_p_implied_B_numerators:candidateForP,
  printed_count_group_vs_group:pearson(45,23,58,32), alternative_count_group_vs_group:pearson(45,23,51,39),
  followup_b_12_percent_if_n90:fmt(1200/90), n_candidates_through158_for_numerator12_and_24_1_percent:possibleDWith12,
  followup_6_vs_12:pearson(6,62,12,78)
 },
 discrete_logistic:pRows,
 coefficient_interval_compatibility:ciRows.map(row=>{
  const [k,b,se,p,or,l,u]=row;return {label:k, b,se,printed_p:p,printed_or:or,printed_ci:[l,u], p_from_centers:fmt(tail(b/se)), p_box:waldPbox(b,se),
  same_orientation:solveCoef(row,1),reverse_orientation:solveCoef(row,-1)}
 }),
 net_flow_conditional_wald:{
  point_from_center:fmt(Math.exp(1.758)), lower_from_centers:fmt(Math.exp(1.758-z95*4.108)),upper_from_centers:fmt(Math.exp(1.758+z95*4.108)),
  upper_bound_from_full_rounding:[Math.exp(1.7575+z95*4.1075),Math.exp(1.7585+z95*4.1085)].map(x=>fmt(x)),
  printed_upper_as_decimal:18.126},
 binary_result_positive_control:pearson(58,10,58,32),
 older_report:{
  doi:"10.3389/fneur.2022.1062239", n1,n2,total:totalOlder, group_means_months:[m1,m2], printed_overall_mean_months:24,
  pooled_followup_mean_months:fmt(ft), pooled_followup_box:[fmt(ft-.005),fmt(ft+.005)], pooled_ccos_mean:fmt(C), pooled_ccos_sample_SD:fmt(SD),
  printed_ccos:[13.45,1.87]
 }
};
if(JSON.stringify(candidatePre)!=="[51]"||!prints(result.table2.alternative_count_group_vs_group.p,.225)||
  pRows[2].or_match_count!==0 || pRows[3].all_except_p_match_count!==1 || !pRows[3].full[0].p_rounds_to_print ||
  ciRows.slice(1,6).some(row=>solveCoef(row,1).closed_match||!solveCoef(row,-1).interior)||
  ciRows.slice(-3).some(row=>!solveCoef(row,1).interior||solveCoef(row,-1).closed_match)||
  prints(pRows[1].full[0].p,.093)||!prints(ft,23,0)||!prints(C,13.45,2)||!prints(SD,1.87,2))
 throw Error("Unexpected result");
console.log(JSON.stringify(result,null,2));
