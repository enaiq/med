// Published group statistics only; no runtime dependencies or inputs.
const fact = (x, d=9) => Number(x.toFixed(d));
function decimalBox(x){return [x-.005,x+.005];}
function pooled(kind,n,rows){
  const [all,g1,g2]=rows;
  const g1m=decimalBox(g1[0]),g2m=decimalBox(g2[0]),allm=decimalBox(all[0]);
  const meanRange=[(g1m[0]+g2m[0])/2,(g1m[1]+g2m[1])/2];
  const medianRange=[Math.min(g1m[0],g2m[0]),Math.max(g1m[1],g2m[1])];
  const dMin=Math.max(0,g2m[0]-g1m[1],g1m[0]-g2m[1]);
  const dMax=Math.max(Math.abs(g2m[1]-g1m[0]),Math.abs(g1m[1]-g2m[0]));
  const one=(k,s1,s2,d)=>Math.sqrt(((n-k)*(s1*s1+s2*s2)+n*d*d/2)/(2*n-k));
  const g1s=decimalBox(g1[1]),g2s=decimalBox(g2[1]),alls=decimalBox(all[1]);
  const sampleSdRange=[one(1,g1s[0],g2s[0],dMin),one(1,g1s[1],g2s[1],dMax)];
  const populationSdRange=[one(0,g1s[0],g2s[0],dMin),one(0,g1s[1],g2s[1],dMax)];
  const meet=([lo,hi],[a,b])=>Math.max(lo,a)<Math.min(hi,b);
  const rounded=(xs)=>xs.map(x=>fact(x));
  return {
    kind, group_n:[n,n], print:rows, mean_centre:fact((g1[0]+g2[0])/2),
    mean_box:rounded(meanRange), print_location_box:rounded(allm),
    mean_box_intersects_print:meet(meanRange,allm),
    mean_gap_at_least:fact(Math.max(0,meanRange[0]-allm[1],allm[0]-meanRange[1])),
    median_box_if_midpoint_medians:rounded(medianRange),
    median_box_intersects_print:meet(medianRange,allm),
    median_gap_at_least:fact(Math.max(0,medianRange[0]-allm[1],allm[0]-medianRange[1])),
    sample_sd_centre:fact(one(1,g1[1],g2[1],Math.abs(g1[0]-g2[0]))),
    sample_sd_box:rounded(sampleSdRange),
    sample_sd_box_intersects_print:meet(sampleSdRange,alls),
    population_sd_centre:fact(one(0,g1[1],g2[1],Math.abs(g1[0]-g2[0]))),
    population_sd_box:rounded(populationSdRange),
    population_sd_box_intersects_print:meet(populationSdRange,alls),
    print_sd_box_if_ordinary_sd:rounded(alls)
  };
}
const moments=[
  pooled("disease_duration_years",60,[[2.13,3.66],[2.65,4.32],[3.20,3.85]]),
  pooled("age_years",60,[[47.58,14.42],[40.23,13.30],[54.94,11.51]]),
  pooled("age_at_onset_years",60,[[45.56,14.74],[38.46,14.56],[52.67,11.31]]),
  pooled("education_years",60,[[9.91,3.64],[10.17,3.68],[9.65,3.62]])
];
function choose(n,k){
  if(k<0||k>n)return 0n;
  k=Math.min(k,n-k);
  let q=1n;
  for(let i=1;i<=k;i++)q=q*BigInt(n-i+1)/BigInt(i);
  return q;
}
function erfc(x){
  const n=4096,h=12/n;
  const f=(a)=>Math.exp(-(a*a));
  let t=f(x)+f(x+12);
  for(let i=1;i<n;i++)t+=(i%2?4:2)*f(x+h*i);
  return Math.min(1,2*t*h/(3*Math.sqrt(Math.PI)));
}
function tests([a,b,c,d],p){
  const R=a+b,S=c+d,C=a+c,D=b+d,N=R+S;
  const scale=N/(R*S*C*D), dif=Math.abs(a*d-b*c);
  const pearson=scale*dif*dif,yates=scale*Math.max(0,dif-N/2)**2;
  const nb=choose(N,R),observed=choose(C,a)*choose(D,R-a);
  let lower=0n,upper=0n,two=0n;
  for(let k=Math.max(0,R-D);k<=Math.min(R,C);k++){
    const ways=choose(C,k)*choose(D,R-k);
    if(k<=a)lower+=ways;
    if(k>=a)upper+=ways;
    if(ways<=observed)two+=ways;
  }
  const vals={
    Pearson:erfc(Math.sqrt(pearson/2)),
    Yates:erfc(Math.sqrt(yates/2)),
    Fisher_two_sided_probability_ordered:Number(two)/Number(nb),
    Fisher_lower_inclusive:Number(lower)/Number(nb),
    Fisher_upper_inclusive:Number(upper)/Number(nb)
  };
  const pMatches=(v)=>typeof p==="number"?Math.abs(v-p)<.0005:v<.001;
  return {cells:[a,b,c,d],printed_p:p,
    statistics:{pearson_chi_square_df1:fact(pearson,11),yates_chi_square_df1:fact(yates,11)},
    p_values:Object.fromEntries(Object.entries(vals).map(([k,v])=>[k,fact(v,12)])),
    at_print_precision:Object.keys(vals).filter(k=>pMatches(vals[k]))};
}
const published=[
  ["sex_M_F", [47,73,30,30],.110,[25,35,22,38],.709],
  ["depression_yes_no",[20,100,0,60],"<.001",[12,48,8,52],.463],
  ["anxiety_yes_no",[29,91,2,58],"<.001",[17,43,12,48],.394],
  ["cognitive_disorder_yes_no",[36,84,5,55],.001,[15,45,21,39],.319],
  ["sleep_disorder_yes_no",[76,44,15,45],"<.001",[43,17,33,27],.088],
  ["excessive_daytime_sleepiness_yes_no",[27,93,14,46],1,[12,48,15,45],.662]
];
const comparisons=published.map(([kind,tableA,pA,tableB,pB])=>({
  kind,
  patients_vs_controls:tests(tableA,pA),
  cervical_vs_blepharospasm:tests(tableB,pB)
}));
if(moments[0].mean_box_intersects_print||moments[0].median_box_intersects_print||
    moments[0].sample_sd_box_intersects_print||moments[0].population_sd_box_intersects_print||
    !moments.slice(1).every(r=>r.mean_box_intersects_print))
  throw Error("Unexpected duration or neighboring control check");
if(comparisons[0].patients_vs_controls.at_print_precision.join(",")!=="Fisher_lower_inclusive"||
   !comparisons.every(r=>r.cervical_vs_blepharospasm.at_print_precision.includes("Fisher_two_sided_probability_ordered")))
  throw Error("Unexpected group-wise test control");
console.log(JSON.stringify({source:"10.1002/brb3.592; Table 1",moments,comparisons},null,2));
