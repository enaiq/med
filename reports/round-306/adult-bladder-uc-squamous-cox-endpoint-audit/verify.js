"use strict";
// Audit support: ordinary one-df Pearson replay from public Table 1 counts only.
const sdPos={total:227,recurrence:72,ageRange:[24,90]};
const sdNeg={total:1449,recurrence:359,ageRange:[26,92]};
const data=[[sdPos.recurrence,sdPos.total-sdPos.recurrence],[sdNeg.recurrence,sdNeg.total-sdNeg.recurrence]];
const [[a,b],[c,d]]=data;
const cohortSize=a+b+c+d;
const chi=cohortSize*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
// erfc(sqrt(chi/2)) for chi-square(1) right-tail via composite Simpson integration of erf.
const x=Math.sqrt(chi/2), segments=1024, step=x/segments;
let s=1+Math.exp(-x*x);
for(let i=1;i<segments;i++)s+=(i%2?4:2)*Math.exp(-((i*step)**2));
const rightTail=1-2/Math.sqrt(Math.PI)*(step/3)*s;
const round=(x,n)=>Number(x.toFixed(n));
const content={
  doi:"10.1186/s12885-017-3520-1",
  cox_labels:{statisticalMethods:"overall survival",table3_and_results:"cancer specific survival"},
  squamous_differentiation_table3:{
    univariable:{HR:2.091,CI:[1.709,2.557],P:"<.001"},
    multivariable:{HR:2.068,CI:[1.693,2.526],P:"<.001"}
  },
  pT1_cohort:{cohortSize,all_printed_age_years:[24,92],sdPos,sdNeg},
  recurrence_control:{
    table_pos_then_neg_by_recurrence_then_other:data,
    p_published:".026",
    pearson_chisq:round(chi,9),
    df:1,
    right_tail_p:round(rightTail,9),
    p_rounds_to_published:round(rightTail,3)===0.026
  }
};
if(cohortSize!==1676||!(content.recurrence_control.p_rounds_to_published))throw Error("Published aggregate positive control did not reproduce");
console.log(JSON.stringify(content,null,2));
