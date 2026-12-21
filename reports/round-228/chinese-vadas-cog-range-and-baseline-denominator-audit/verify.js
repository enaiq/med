"use strict";
const fs=require("node:fs"),path=require("node:path");
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const tab=a.huang2026.table1,n=tab.group_n, R=(x,k)=>Number(x.toFixed(k)),out10=x=>R(x,10);
function logGamma(z){
  const c=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
  if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);
  z--;let x=.9999999999998099;for(let i=0;i<c.length;i++)x+=c[i]/(z+i+1);
  const t=z+c.length-.5;return Math.log(2*Math.PI)/2+(z+.5)*Math.log(t)-t+Math.log(x);
}
function betaContinued(a,b,x) {
  const f0=1e-300, nn=y=>Math.abs(y)<f0?f0:y;
  let c=1,d=1/nn(1-(a+b)*x/(a+1)),f=d;
  for(let k=1;k<300;k++){
    const z=2*k;let h=k*(b-k)*x/((a+z-1)*(a+z));
    d=1/nn(1+h*d);c=nn(1+h/c);f*=d*c;
    h=-(a+k)*(a+b+k)*x/((a+z)*(a+z+1));
    d=1/nn(1+h*d);c=nn(1+h/c);const fac=d*c;f*=fac;
    if(Math.abs(fac-1)<2e-14)break;
  }return f;
}
function ib(a,b,x) {
  if(x===0||x===1)return x;
  const z=Math.exp(logGamma(a+b)-logGamma(a)-logGamma(b)+a*Math.log(x)+b*Math.log1p(-x));
  return x<(a+1)/(a+b+2)?z*betaContinued(a,b,x)/a:1-z*betaContinued(b,a,1-x)/b;
}
const pVisible=x=>x<1e-8?Number(x.toPrecision(11)):out10(x);
function pT(t,df){return ib(df/2,.5,df/(df+t*t));}
function pChi1(c){
  const x=Math.sqrt(c/2);let u=x,s=x;
  for(let i=1;i<100;i++){u*=-x*x/i;s+=u/(2*i+1);if(Math.abs(u)<1e-16)break;}
  return 1-2/Math.sqrt(Math.PI)*s;
}
function binary(o){
  const [x,y]=o.counts,[u,v]=[n[0]-x,n[1]-y],N=n[0]+n[1], stat=N*(x*v-u*y)**2/(n[0]*n[1]*(x+y)*(u+v)),p=pChi1(stat);
  return {printed_counts:[x,y],printed_percent:o.percentages,
    within_column_percent:[100*x/n[0],100*y/n[1]].map(out10),
    across_positive_row_percent:[100*x/(x+y),100*y/(x+y)].map(out10),
    relative_to_both_groups_percent:[100*x/N,100*y/N].map(out10),
    pearson_chi_square:out10(stat),upper_tail_p:out10(p),
    printed_pearson_pair_matches:R(stat,3)===o.statistic&&R(p,3)===o.p};
}
function continuous(o){
  const [m0,m1]=o.means,[s0,s1]=o.SDs,d=m1-m0, e=Math.sqrt(s0*s0/n[0]+s1*s1/n[1]);
  const t=d/e,df=n[0]+n[1]-2,wd=e**4/(((s0*s0/n[0])**2)/(n[0]-1)+((s1*s1/n[1])**2)/(n[1]-1));
  const lo=(d-.010)/Math.sqrt((s0+.005)**2/n[0]+(s1+.005)**2/n[1]);
  const hi=(d+.010)/Math.sqrt((s0-.005)**2/n[0]+(s1-.005)**2/n[1]);
  return {t:out10(t),student_df:df,p_student:pVisible(pT(t,df)),Welch_df:out10(wd),p_welch:pVisible(pT(t,wd)),
    print_t_or_Z:o.statistic,ordinary_t_if_same_rounded_fields:[out10(lo),out10(hi)],
    printed_t_rounding_interval_overlaps:(o.statistic-.0005)<hi&&(o.statistic+.0005)>lo,
    student_p_if_printed_statistic_is_t:pVisible(pT(o.statistic,df))};
}
const h=binary(tab.hypertension),m=binary(tab.male),age=continuous(tab.age),vad=continuous(tab.vadas);
const cmp=a.guideline2018.direct_vadas_compare_ref;
const out={h,m,age,vad,
  formal_ranges:[a.huang2026.vadas_scale_range,a.jia2018.vadas_total_range],
  source_LADIS_three_group_total:cmp.group_counts.reduce((x,y)=>x+y,0)};
if(!h.printed_pearson_pair_matches||!m.printed_pearson_pair_matches||
  R(h.within_column_percent[1],0)===tab.hypertension.percentages[1]||
  !m.across_positive_row_percent.every((x,i)=>R(x,0)===tab.male.percentages[i])||
  age.printed_t_rounding_interval_overlaps||!vad.printed_t_rounding_interval_overlaps||
  out.source_LADIS_three_group_total!==cmp.total)throw Error("expected checks failed");
console.log(JSON.stringify(out,null,2));
