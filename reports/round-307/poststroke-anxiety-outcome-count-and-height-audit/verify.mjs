// Only public group-level printed inputs and ordinary two-sample tests.
const p={
  "study": {
    "n": 947,
    "group_sizes": [
      809,
      138
    ],
    "stroke_type": [
      860,
      87
    ],
    "anxiety_severity_counts": [
      112,
      20,
      6
    ],
    "anxiety_percent": 14.57
  },
  "table2": {
    "current_smoker": 307,
    "previous_smoker": 44,
    "no_smoking": 805,
    "bmi_No": 596,
    "current_drinker": 115,
    "previous_drinker": 27
  },
  "table3": {
    "male_by_anxiety": [
      521,
      87
    ],
    "female_by_anxiety": [
      288,
      51
    ],
    "age_means": [
      66.79,
      59.92
    ],
    "age_sd": [
      10.69,
      10.72
    ],
    "age_printed_t": 6.97
  },
  "table4": {
    "smoking_by_anxiety": {
      "current": [
        258,
        49
      ],
      "previous": [
        35,
        9
      ],
      "no": [
        516,
        80
      ]
    },
    "drinking_by_anxiety": {
      "current": [
        100,
        15
      ],
      "previous": [
        18,
        9
      ],
      "no": [
        691,
        114
      ]
    },
    "height": {
      "means": [
        162.74,
        162.85
      ],
      "sd": [
        7.4,
        7.18
      ],
      "printed_statistic": -0.12,
      "printed_p": 0.01
    }
  }
};
const sum = a => a.reduce((x, y) => x+y, 0);
const pct=(x,n)=>100*x/n;
const [n1,n2]=p.study.group_sizes;
const gammaCoeff=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-0.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
function logGamma(z){
  const w=z-1, t=w+7.5;
  let x=0.99999999999980993;
  gammaCoeff.forEach((c,i)=>{x+=c/(w+i+1);});
  return .5*Math.log(2*Math.PI)+(w+.5)*Math.log(t)-t+Math.log(x);
}
function studentP2(t,df){
  const a=Math.abs(t), steps=256, h=a/steps;
  const k=Math.exp(logGamma((df+1)/2)-logGamma(df/2)-.5*Math.log(df*Math.PI));
  const kern=x=>Math.exp(-(df+1)/2*Math.log1p(x*x/df));
  let s=kern(0)+kern(a);
  for(let i=1;i<steps;i++)s+=(i%2?4:2)*kern(i*h);
  return 1-2*k*h*s/3;
}
function pooledSE(s1,s2){
  return Math.sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/(n1+n2-2)*(1/n1+1/n2));
}
const h=p.table4.height;
const d=h.means[0]-h.means[1];
const pooled_t=d/pooledSE(...h.sd), pooled_df=n1+n2-2;
const [v1,v2]=[h.sd[0]*h.sd[0]/n1,h.sd[1]*h.sd[1]/n2];
const welch_t=d/Math.sqrt(v1+v2);
const welch_df=(v1+v2)**2/(v1*v1/(n1-1)+v2*v2/(n2-1));
const age_t=(p.table3.age_means[0]-p.table3.age_means[1])/pooledSE(...p.table3.age_sd);

const smoking=Object.fromEntries(Object.entries(p.table4.smoking_by_anxiety).map(([k,v])=>[k,sum(v)]));
const drinking=Object.fromEntries(Object.entries(p.table4.drinking_by_anxiety).map(([k,v])=>[k,sum(v)]));
const results={
  group_and_role:{
    study_total:p.study.n,stroke_type_counts:p.study.stroke_type,sum_stroke_type_counts:sum(p.study.stroke_type),
    no_anxiety_and_anxiety_n_from_table3_gender:p.table3.male_by_anxiety.map((x,i)=>x+p.table3.female_by_anxiety[i]),
    anxiety_severity_counts:p.study.anxiety_severity_counts,anxiety_n:sum(p.study.anxiety_severity_counts),
    calculated_anxiety_percent:pct(sum(p.study.anxiety_severity_counts),p.study.n)
  },
  count_ledger:{
    table2_smoking_sum:p.table2.current_smoker+p.table2.previous_smoker+p.table2.no_smoking,
    excess_at_table2_print_over_n:p.table2.current_smoker+p.table2.previous_smoker+p.table2.no_smoking-p.study.n,
    table4_smoking_margin:smoking,table4_drinking_margin:drinking,
    smoking_total:sum(Object.values(smoking)),drinking_total:sum(Object.values(drinking)),
    printed_805_matches_no_drinking:p.table2.no_smoking===drinking.no,
    no_smoking_596_matches_printed_BMI_No:p.table2.bmi_No===smoking.no
  },
  ordinary_height_condition:{
    printed_statistic:h.printed_statistic,printed_p:h.printed_p,n:[n1,n2],
    pooled:{t:pooled_t,df:pooled_df,p_two_sided:studentP2(pooled_t,pooled_df)},
    welch:{t:welch_t,df:welch_df,p_two_sided:studentP2(welch_t,welch_df)},
    p_two_sided_at_printed_statistic_if_pooled_t:studentP2(h.printed_statistic,pooled_df),
    p_two_sided_interval_if_t_rounded_to_printed_statistic:[studentP2(-.125,pooled_df),studentP2(-.115,pooled_df)],
    ordinary_pooled_t_interval_if_means_and_SD_are_rounded:[
      (d-.01)/pooledSE(...h.sd.map(x=>x-.005)),
      (d+.01)/pooledSE(...h.sd.map(x=>x+.005))
    ],
    positive_control_age_statistic:age_t,printed_age_statistic:p.table3.age_printed_t
  }
};
console.log(JSON.stringify(results,null,2));
