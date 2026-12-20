"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const d = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const sum = a => a.reduce((v, w) => v + w, 0);
const round = (v, k=9) => +v.toFixed(k);
const within = (p, printed) => Math.abs(p - Number(printed)) <= 0.00005 + 1e-14;
function chiTail(x, df) {
  if (x <= 0) return 1;
  const a = df/2, z = x/2, logGamma = df === 1 ? Math.log(Math.sqrt(Math.PI)) : df === 2 ? 0 : Math.log(Math.sqrt(Math.PI)/2);
  assert.ok(df >= 1 && df <= 3);
  const scale = Math.exp(a * Math.log(z) - z - logGamma);
  if (z < a+1) {
    let term=1/a, acc=term;
    for (let i=1;i<=200;i++) {term*=z/(a+i); acc+=term; if (Math.abs(term)<1e-16*Math.abs(acc)) break;}
    return Math.max(0,1-acc*scale);
  }
  let b=z+1-a, c=1e300, v=1/b, h=v;
  for (let i=1;i<=200;i++) {
    const w=-i*(i-a);
    b+=2; v=b+w*v; c=b+w/c;
    if (Math.abs(v)<1e-300) v=1e-300;
    if (Math.abs(c)<1e-300) c=1e-300;
    v=1/v; const delta=v*c; h*=delta;
    if (Math.abs(delta-1)<1e-15) break;
  }
  return Math.min(1,scale*h);
}
function pearson(a,b,cc=0){
  const n=sum(a), m=sum(b), N=n+m;
  return sum(a.map((v,i)=>{
    const ka=n*(v+b[i])/N, kb=m*(v+b[i])/N;
    assert.ok(ka>0 && kb>0);
    return Math.max(0,Math.abs(v-ka)-cc)**2/ka + Math.max(0,Math.abs(b[i]-kb)-cc)**2/kb;
  }));
}
function linear(a,b) {
  const n=sum(a), m=sum(b), N=n+m, z=a.map((v,i)=>v+b[i]);
  const avg=sum(z.map((v,i)=>v*i))/N;
  const vx=sum(z.map((v,i)=>v*(i-avg)**2))/N;
  const cov=sum(b.map((v,i)=>v*(i-avg)))/N;
  return (N-1)*cov**2/(vx*(n/N)*(m/N));
}
const lf=[0];
for(let i=1;i<=d.fall_cohort.total;i++) lf.push(lf.at(-1)+Math.log(i));
const lchoose=(n,k)=>lf[n]-lf[k]-lf[n-k];
function fisher(a,b){
  const N=sum(a)+sum(b), K=a[0]+b[0], m=sum(a);
  const logP=x=>lchoose(K,x)+lchoose(N-K,m-x)-lchoose(N,m);
  let p=0;
  for(let i=Math.max(0,m-(N-K));i<=Math.min(m,K);i++) if(logP(i)<=logP(a[0])+1e-10) p+=Math.exp(logP(i));
  return Math.min(1,p);
}
const c=d.fall_cohort, v=d.validation, dom=d.domestic_journal;
const knownHT=c.possible_hypertension_denominators.map(({count,display,max})=>{
  const p=BigInt(display.replace(".","")); const ans=[];
  for(let n=count;n<=max;n++){
    const denominator=BigInt(n), numerator=BigInt(count)*20000n;
    if(numerator>=(2n*p-1n)*denominator && numerator<=(2n*p+1n)*denominator)ans.push(n);
  }
  return ans;
});
assert.deepEqual(knownHT,[[485],[78]]);
assert.equal(c.rows.length,24);
const tab=c.rows.map(({row,noFall:a,fall:b,p})=>{
  const n=sum(a),m=sum(b),N=n+m,df=a.length-1,x=pearson(a,b);
  assert.deepEqual([n,m],row==="Hypertension"?knownHT.map(z=>z[0]):[c.no_fall_1yr,c.fall_1yr]);
  const nominal=chiTail(x*(N-1)/N,df), line=c.ordered_rows.includes(row)?chiTail(linear(a,b),1):null;
  return {row,n_no:n,n_yes:m,df,printed:p,pearson_chi_square:round(x),pearson_p:round(chiTail(x,df)),finite_nominal_p:round(nominal),finite_nominal_matches:within(nominal,p),linear_trend_p:line===null?null:round(line),linear_trend_matches:line===null?null:within(line,p),
    ...(a.length===2?{yates_p:round(chiTail(pearson(a,b,0.5),1)),fisher_probability_ordering_p:round(fisher(a,b))}:{})};
});
const reportedADL=tab.filter(z=>z.row==="ADL"||z.row==="IADL");
const inverse=c.rows.filter(z=>z.row==="ADL"||z.row==="IADL").map(({row,noFall,fall,p})=>{
  const positives=noFall[0]+fall[0],N=c.total;
  const candidates=[c.fall_1yr,c.fall_prior_yr].map(m=>{
    const n=N-m, all=[];
    for(let x=Math.max(0,positives-n);x<=Math.min(positives,m);x++){
      const chi=(N-1)*(N*x-m*positives)**2/(n*m*positives*(N-positives));
      all.push(chiTail(chi,1));
    }
    return {fall_margin:m,tested_tables:all.length,compatible:all.filter(val=>within(val,p)).length,closest_p:round(all.reduce((left,right)=>Math.abs(left-Number(p))<=Math.abs(right-Number(p))?left:right))};
  });
  return {row,variable_positive_total:positives,candidates};
});
const gap=[];
for(let m=1;m<=v.final_chinese_items;m++){
  const den=v.maximum_equal_item_score*m;
  for(let s=0;s<=den;s++)if(100*s>v.digits.change_percent_group_low_max*den && 100*s<v.digits.change_percent_group_mid_min*den)gap.push([m,s]);
}
assert.deepEqual(gap,Array.from({length:23},(_,i)=>[i+1,i+1]));
assert.equal(Math.round(sum(v.principal_component_variance_percent.map(Number))*10)/10,Number(v.reported_pca_total_percent));
const cognition=c.rows.find(x=>x.row==="Cognitive impairment");
const a=cognition.fall[0], b=cognition.noFall[0], ap=cognition.fall[1], bp=cognition.noFall[1];
const crude=a*bp/(b*ap), se=Math.sqrt(1/a+1/b+1/ap+1/bp);
const bounds=[-1,1].map(sign=>Math.exp(Math.log(crude)+sign*1.959963984540054*se));
assert.deepEqual([crude,...bounds].map(p=>p.toFixed(2)),Object.values(c.cognition_followup_or));
assert.equal(tab.filter(z=>z.finite_nominal_matches).length,8);
assert.equal(tab.filter(z=>z.linear_trend_matches).length,2);
assert.ok(inverse.every(z=>z.candidates.every(y=>y.compatible===0)));
const verdict={
  hong_kong_scale:{english_items:v.source_english_items,final_items:v.final_chinese_items,added_items_in_review_label:d.chinese_team_review.display_adlq_cv_items-v.final_chinese_items,admissible_denominators_yielding_gap:gap.length,unique_gap_fraction:"1/3",whole_percent_at_gap:33,if_weighted_0_to_3_all_23_but_denominator_28_max_percent:round(100*v.final_chinese_items/d.chinese_team_review.display_adlq_cv_items),factor_variance_sum_percent:round(sum(v.principal_component_variance_percent.map(Number)),2)},
  beijing:{htn_denominators:knownHT,nominal_matches:tab.filter(x=>x.finite_nominal_matches).map(x=>x.row),ordinal_trend_matches:tab.filter(x=>x.linear_trend_matches).map(x=>x.row),combined_matches:tab.filter(x=>x.finite_nominal_matches||x.linear_trend_matches).length,adl_comparisons:reportedADL,fixed_margin_sensitivity:inverse,positive_control_cognition_followup_crude_or:{point:round(crude),ci:bounds.map(z=>round(z))},table_1_all_categorical_rows:tab},
  domestic_abstract_pair_delta:round(+dom.public_abstract_adlq_means[1]-dom.public_abstract_adlq_means[0],2)
};
process.stdout.write(JSON.stringify(verdict,null,2)+"\n");
