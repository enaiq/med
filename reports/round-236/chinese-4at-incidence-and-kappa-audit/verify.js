// Node.js 18+。基于公开聚合地复算；字典只保留组层级。
"use strict";
const fs=require("node:fs"),path=require("node:path");
const raw=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const c=raw.cheng_adult_transition_ward,l=raw.liu_adult_dementia_and_infarction;
const fx=(x,d=9)=>Number(x.toFixed(d)),must=(x,msg)=>{if(!x)throw Error(msg);};
const roundWindow=(p,d)=>[p-.5*10**(-d),p+.5*10**(-d)];
const cmp=(x,w)=>x>=w[0]-1e-12&&x<=w[1]+1e-12;
function simpson(f,a,b,n=8192){
 const h=(b-a)/n;let s=f(a)+f(b);
 for(let k=1;k<n;k++)s+=(k%2?4:2)*f(a+k*h);
 return s*h/3;
}
const gauss=(z)=>2*simpson(x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI),Math.abs(z),12);
const student=(t,v)=>{
 const f=x=>Math.exp(-.5*(v+1)*Math.log1p(x*x/v));
 return simpson(f,Math.abs(t),60)/simpson(f,0,60);
};
function comb(n,k){let z=1;for(let i=1;i<=k;i++)z*=(n-i+1)/i;return z;}
function from2x2([a,b,d,e]){
 const n=a+b+d+e,q=(a+b)*(d+e)*(a+d)*(b+e),v=Math.abs(a*e-b*d);
 const pearson=n*v*v/q,yates=n*Math.max(0,v-n/2)**2/q;
 const row1=a+b,row2=d+e,co1=a+d;
 const prob=k=>comb(row1,k)*comb(row2,co1-k)/comb(n,co1),fObs=prob(a);
 let f=0;for(let i=Math.max(0,co1-row2);i<=Math.min(co1,row1);i++){const g=prob(i);if(g<=fObs+1e-15)f+=g;}
 return {pearson_chi2:fx(pearson),pearson_p:fx(gauss(Math.sqrt(pearson))),
         yates_chi2:fx(yates),yates_p:fx(gauss(Math.sqrt(yates))),fisher_two_sided_p:fx(f)};
}
const [f,g]=[c.former,c.later];
const incidence=from2x2([g.incident_4AT_cases,g.n-g.incident_4AT_cases,f.incident_4AT_cases,f.n-f.incident_4AT_cases]);
const sex=from2x2([f.male,f.female,g.male,g.female]);
const delta=f.age_mean-g.age_mean;
const denom=(s,t)=>Math.sqrt(s*s/f.n+t*t/g.n);
const t_sd=delta/denom(f.age_print_plusminus,g.age_print_plusminus),t_se=delta/Math.hypot(f.age_print_plusminus,g.age_print_plusminus);
const [muL,muU]=roundWindow(f.age_mean,c.printed_age_digits),[mvL,mvU]=roundWindow(g.age_mean,c.printed_age_digits);
const [sL,sU]=roundWindow(f.age_print_plusminus,c.printed_age_digits),[vL,vU]=roundWindow(g.age_print_plusminus,c.printed_age_digits);
const age={n:[f.n,g.n],printed_t:c.printed.age_t,printed_p:c.printed.age_p,ordinary_independent_t_if_SD:fx(t_sd),
           independent_t_broad_window_if_SD:[fx((muL-mvU)/denom(sU,vU)),fx((muU-mvL)/denom(sL,vL))],
           conditional_t_if_two_group_SEs:fx(t_se),conditional_two_sided_p_equal_variance_reference_df:fx(student(t_se,f.n+g.n-2))};
must(age.independent_t_broad_window_if_SD[0]>c.printed.age_t,"separate age bounds");
must(fx(t_se,3)===c.printed.age_t&&fx(age.conditional_two_sided_p_equal_variance_reference_df,3)===c.printed.age_p,"conditional SE index");
must(fx(sex.pearson_chi2,3)===c.printed.gender_chi&&fx(sex.pearson_p,3)===c.printed.gender_p,"sex positive");
must(fx(100*f.incident_4AT_cases/f.n,1)===c.printed.former_incidence_percent&&fx(100*g.incident_4AT_cases/g.n,1)===c.printed.later_incidence_percent,"incidence positive");
must(incidence.pearson_p<.05&&incidence.yates_p>.05&&incidence.fisher_two_sided_p>.05,"alternative reference values");
function inHundred(k,n,v,rule){
 const t=Math.round(100*v),z=200*k,lo=(2*t-1)*n,hi=(2*t+1)*n;
 if(rule==="half-up")return z>=lo&&z<hi;
 if(rule==="half-even")return (z>lo&&z<hi)||((t%2===0)&&(z===lo||z===hi));
 return z>=lo&&z<=hi;
}
function getGrid(n,r,rule){
 const ans=[];for(let pos=1;pos<n;pos++){
  const neg=n-pos;
  for(let tp=0;tp<=pos;tp++){
   if(!inHundred(tp,pos,r.sensitivity,rule))continue;
   for(let tn=0;tn<=neg;tn++){
    if(!inHundred(tn,neg,r.specificity,rule))continue;
    const predPlus=tp+neg-tn;
    const base=(pos*predPlus+neg*(n-predPlus))/(n*n);
    ans.push({pos,kappa:((tp+tn)/n-base)/(1-base)});
   }
  }
 }
 return ans;
}
function gridSummary(g){
 return {compatible_aggregate_2x2_tables:g.length,kappa_max:fx(Math.max(...g.map(v=>v.kappa)))};
}
const grids=Object.fromEntries(["half-up","half-even","closed"].map(rule=>[rule,l.groups.map(g=>getGrid(l.n,g,rule))]));
must(grids["half-up"][0].length===24&&grids["half-up"][1].length===29&&grids.closed[0].length===25&&grids["half-even"][0].length===25,"ties");
const byCase=Object.entries(grids).map(([rule,[a,b]])=>{
 const common=[...new Set(a.map(v=>v.pos).filter(p=>b.some(q=>q.pos===p)))].sort((x,y)=>x-y);
 const filter=g=>g.filter(z=>common.includes(z.pos));
 return {rule,"4AT":gridSummary(a),Nu_DESC:gridSummary(b),same_reference_positive_counts:common,
         same_reference_kappa_max:[gridSummary(filter(a)).kappa_max,gridSummary(filter(b)).kappa_max]};
});
const bounds=l.groups.map(r=>{
 const a=roundWindow(r.sensitivity,2),b=roundWindow(r.specificity,2),c=roundWindow(r.kappa,2);
 const up=2*(a[1]+b[1]-1)/(a[0]+b[0]+2*Math.sqrt((1-a[1])*(1-b[1])));
 must(up<c[0],"prevalence-free wide bound");
 const v=roundWindow(r.bayes_cv_percent,1).map(x=>x*l.n/100);
 must(Math.ceil(v[0])>Math.floor(v[1]),"CV equal weight full N");
 return {tool:r.tool,conservative_kappa_upper_all_prevalences:fx(up),printed_kappa_rounding_window:c.map(z=>fx(z)),
         only_if_equal_weight_complete_single_prediction_count_window_CV:v.map(z=>fx(z))};
});
const ans={cheng:{incidence,visible_printed_pair_p_if_chi2_1df:fx(gauss(Math.sqrt(c.printed.incidence_chi))),
                   incidence_percent_printed_as_expected:[c.printed.former_incidence_percent,c.printed.later_incidence_percent],age,sex_positive_control:sex},
           liu:{same_binary_threshold_and_comparison_conditional_bounds:bounds,conditional_grids:byCase,
                two_sided_normal_p_for_auc_z:fx(gauss(l.printed_auc_z))}};
console.log(JSON.stringify(ans,null,2));
