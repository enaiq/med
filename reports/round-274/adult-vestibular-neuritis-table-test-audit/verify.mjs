// Published aggregate counts only; see sources.json.
const table = {
  groups: [11,47],
  nerve: [[6,5],[30,17]], nerve3: [34,2,22],
  dhi:[[9,2],[22,25]], nystagmus:[[2,9],[31,16]]
};
const sum=a=>a.reduce((u,v)=>u+v,0);
const round=(x,d=12)=>Number(x.toFixed(d));
const C=(n,k)=>{
  if(k<0||k>n)return 0n;
  k=Math.min(k,n-k);
  let prod=1n;
  for(let i=1;i<=k;i++)prod=prod*BigInt(n-k+i)/BigInt(i);
  return prod;
};
const p1=q=>{
  // chi-square survival function at df 1: erfc(sqrt(q/2)).
  const x=Math.sqrt(q/2);
  let unit=x, series=x;
  for(let k=1;k<48;k++){
    unit*=-x*x/k;
    series+=unit/(2*k+1);
  }
  return 1-(2/Math.sqrt(Math.PI))*series;
};
function describe2(a) {
  const [A,B,C0,D]=a.flat(), n=A+B+C0+D, n1=A+B, n2=C0+D, col1=A+C0, col2=B+D;
  const ratio=n/(n1*n2*col1*col2);
  const det=Math.abs(A*D-B*C0);
  const pearson=ratio*det*det;
  const yates=ratio*Math.max(0,det-n/2)**2;
  const wt=x=>C(col1,x)*C(col2,n1-x);
  let w=0n,z=wt(A);
  for(let x=Math.max(0,n1-col2);x<=Math.min(col1,n1);x++)if(wt(x)<=z)w+=wt(x);
  return {counts:a,pearson_chi_square:round(pearson),pearson_p_df1:round(p1(pearson)),yates_chi_square:round(yates),yates_p_df1:round(p1(yates)),fisher_two_sided:round(Number(w)/Number(C(n,n1)))};
}
const n=58, ev=table.groups[0], totals=table.nerve3;
const weight=a=>a.reduce((w,k,i)=>w*C(totals[i],k),1n);
const states=[];
for(let up=0;up<=Math.min(totals[0],ev);up++){
  for(let lo=0;lo<=Math.min(totals[1],ev-up);lo++){
    const both=ev-up-lo;
    if(both<=totals[2])states.push([up,lo,both]);
  }
}
const denominator=C(n,ev);
if(states.reduce((s,a)=>s+weight(a),0n)!==denominator)throw Error("hypergeometric normalization mismatch");
const candidates = [];
for(let lo=0;lo<=totals[1];lo++){
  const a=[table.nerve[0][0]-lo,lo,table.nerve[0][1]];
  const b=totals.map((v,j)=>v-a[j]);
  if(sum(a)!==table.groups[0]||sum(b)!==table.groups[1]||Math.min(...a,...b)<0)continue;
  const target=weight(a);
  const w=states.reduce((s,x)=>s+(weight(x)<=target?weight(x):0n),0n);
  const exact=Number(w)/Number(denominator);
  let chi=0;
  for(let j=0;j<totals.length;j++){
    const e0=totals[j]*ev/n, e1=totals[j]-e0;
    chi+=(a[j]-e0)**2/e0+(b[j]-e1)**2/e1;
  }
  candidates.push({hypothetical_inferior_count_in_ev:lo,hypothetical_2x3:[a,b],ordinary_pearson_df2_p:round(Math.exp(-chi/2)),exact_probability_ordered_p:round(exact),nearest_two_decimals:exact.toFixed(2)});
}
const dhi=describe2(table.dhi), [a,b,c,d]=table.dhi.flat();
const or=a*d/(b*c), half=1.959963984540054*Math.sqrt(1/a+1/b+1/c+1/d);
dhi.crude_or=round(or);
dhi.log_wald_95_ci=[round(Math.exp(Math.log(or)-half)),round(Math.exp(Math.log(or)+half))];
const out={
  scope:"Observed Nanjing aggregate, ages 21–83; all three-layer allocations are conditional arithmetic candidates.",
  screened:100,n:58,group_n:table.groups,
  nerve:{printed_stat:"0.54",printed_p:"0.83",pairing_df1_p:round(p1(0.54)),pairing_df1_p_interval_due_to_stat_rounding:[round(p1(0.545)),round(p1(0.535))],...describe2(table.nerve)},
  closure:{collapsed_nerve_n:[totals[0]+totals[1],totals[2]],collapsed_table3_n:[table.nerve[0][0]+table.nerve[1][0],table.nerve[0][1]+table.nerve[1][1]],three_category_margins:totals,conditional_probability_table_count:states.length},
  three_category_candidates:candidates,
  dhi_positive_control:dhi,
  nystagmus_positive_control:describe2(table.nystagmus)
};
if (candidates.length!==3||candidates.filter(r=>r.nearest_two_decimals==="0.83").length!==1||out.nerve.pairing_df1_p_interval_due_to_stat_rounding[1]>=0.825) throw Error("reported comparison changed");
console.log(JSON.stringify(out,null,2));
