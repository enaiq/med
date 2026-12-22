// 公开数字，用普通统计公式复算，不使用或生成任何个体记录。
const rnd=(x,d=8)=>Number(x.toFixed(d));
const normpdf=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
function normalTwoTail(z) {
  const n=20000, h=(12-z)/n;
  let acc=normpdf(z)+normpdf(12);
  for(let j=1;j<n;j++) acc+=(j%2?4:2)*normpdf(z+j*h);
  return 2*h*acc/3;
}
const printedT=1.973, allowanceT=.0005, beta=-.131;
const n=245, ages=[27,80], width=ages[1]-ages[0];
const ageBinCounts=[83,77,71,14];
// 样本方差的两端贡献至少为 range^2/2。更宽的分母提供保守总体版本。
const bound=(w,denominator)=>w/Math.sqrt(2*denominator);
const effect={direct:-.658,indirect:.065,total:-.593};
const o={
  mudanjiang:{
    sample:{distributed:200,analyzed:194,recovery_percent:97},
    equation3:{outcome:"Zarit caregiver burden",predictor:"positive feelings",
      printed_beta:beta,printed_t:printedT,printed_prose_p:"<.001",
      conditional_signed_t_has_same_sign_as_beta:Math.sign(beta)===Math.sign(printedT),
      largest_rounded_abs_t:rnd(printedT+allowanceT),
      limiting_normal_two_sided_p_lower_bound:rnd(normalTwoTail(printedT+allowanceT))},
    table3:{...effect,recomputed_total:rnd(effect.direct+effect.indirect)}
  },
  shenyang:{
    caregiver_age:{printed_range:ages,printed_mean:59.05,printed_sd:1.00,age_bin_counts:ageBinCounts,
      n_from_age_bins:ageBinCounts.reduce((a,b)=>a+b,0),maximum_effective_n:n,
      exact_endpoint_sample_sd_lower:rnd(bound(width,n-1)),
      rounded_endpoint_sample_sd_lower:rnd(bound(width-1,n-1)),
      rounded_endpoint_population_sd_lower:rnd(bound(width-1,n)),
      printed_sd_rounding_upper:1.005},
    sample:{collected:250,analyzed:245,recovery_percent:98}
  }
};
console.log(JSON.stringify(o,null,2));
