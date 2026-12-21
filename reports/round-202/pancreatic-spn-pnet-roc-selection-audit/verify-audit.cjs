"use strict";

/* Reproduce the public aggregate checks; offline Node.js, standard library. */
const { readFileSync } = require("node:fs");
const { join } = require("node:path");
const data = JSON.parse(readFileSync(join(__dirname, "aggregate-inputs.json"), "utf8")).study;
function ensure(x, why) { if (!x) throw new Error(why); }

// For a percent shown to one decimal, compare ratio*1000 with a half-unit window.
function matches(k,n,tenths) {
  return (2*tenths-1)*n <= 2000*k && 2000*k < (2*tenths+1)*n;
}
function printed(raw) {
  ensure(/^\d+\.\d$/.test(raw), "expected one-place percentage");
  return Number(raw.replace(".",""));
}
function rowsFor(point, maxTotal) {
  const a=printed(point.accuracy), s=printed(point.sensitivity), t=printed(point.specificity);
  const out=[];
  for(let p=1;p<maxTotal;p++) {
    for(let n=1;n+p<=maxTotal;n++) {
      for(let tp=0;tp<=p;tp++) {
        if(!matches(tp,p,s)) continue;
        for(let tn=0;tn<=n;tn++) {
          if(matches(tn,n,t) && matches(tp+tn,p+n,a)) {
            out.push({total:p+n,positive:p,negative:n,TP:tp,FN:p-tp,TN:tn,FP:n-tn});
          }
        }
      }
    }
  }
  return out.sort((a,b)=>a.total-b.total || a.positive-b.positive || a.TP-b.TP);
}
function sumPair(a,b) {
  return {training:a.total,validation:b.total,positive:a.positive+b.positive,
          negative:a.negative+b.negative,total:a.total+b.total};
}
function normalTwoSided(z, n=4096) {
  const f=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
  const h=z/n; let w=f(0)+f(z);
  for(let k=1;k<n;k++)w+=(k%2===0?2:4)*f(k*h);
  return 1 - 2*w*h/3; // Simpson integration of the standard normal PDF.
}
const groups=data.groups;
ensure(groups.SPN+groups.hypo_NF_pNET===groups.total,"published total");
const [train,val]=data.reported_working_points_percent.map(p=>rowsFor(p,groups.total));
ensure(train.map(x=>x.total).join(",")==="49,73","training candidate counts");
ensure(val.map(x=>x.total).join(",")==="20,40,60","validation candidate counts");
const joint=train.flatMap(t=>val.map(v=>sumPair(t,v))).filter(r=>r.total<=groups.total);
ensure(joint.length===1&&joint[0].positive===44&&joint[0].negative===25,"loose common-total check");
const fitGiven = (rows,p,n) => rows.filter(z=>z.positive<=p&&z.negative<=n);
const directions=[
 {positive:"SPN",negative:"hypo_NF_pNET",positive_pool:groups.SPN,negative_pool:groups.hypo_NF_pNET},
 {positive:"hypo_NF_pNET",negative:"SPN",positive_pool:groups.hypo_NF_pNET,negative_pool:groups.SPN},
].map(x=>({...x,candidates_at_most_reported_pool:fitGiven(joint,x.positive_pool,x.negative_pool),
              candidates_with_all_reported_cases:fitGiven(joint,x.positive_pool,x.negative_pool).filter(y=>y.total===groups.total)}));
ensure(directions.every(x=>x.candidates_at_most_reported_pool.length===0),"both label directions excluded");

const sorted=(key)=>[...data.phase_score_aucs_in_order].sort((a,b)=>Number(b[key])-Number(a[key])).map(a=>a.phase);
const above=data.phase_score_aucs_in_order.filter(a=>Number(a.training)>.900 && Number(a.validation)>.900).map(a=>a.phase);
ensure(sorted("training")[0]==="delayed"&&sorted("validation")[0]==="arterial"&&above.join(",")==="arterial","phase roles");

const q=data.categorical_positive_control;
const a=q.SPN.men,b=q.SPN.women,c=q.hypo_NF_pNET.men,d=q.hypo_NF_pNET.women;
ensure(a+b===groups.SPN&&c+d===groups.hypo_NF_pNET,"control counts");
const chi=(a+b+c+d)*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
const p=normalTwoSided(Math.sqrt(chi));
ensure(p.toFixed(4)===q.published_P,"Pearson control reproduces");
const result={
 reported_total:groups.total,
 one_rounding_rule:"nearest half-up in tenths of one percent, each group at one threshold",
 training_candidate_cells:train,
 validation_candidate_cells:val,
 joint_candidates_with_totals_at_most_reported:joint,
 joint_candidates_with_totals_equal_reported:joint.filter(a=>a.total===groups.total),
 role_checks:directions,
 phase_order:{training:sorted("training"),validation:sorted("validation"),both_above_0_900:above},
 positive_control:{chi_square_1df:chi,P_for_1df_chi_square:p,paper_printed:q.published_P}
};
console.log(JSON.stringify(result,null,2));
