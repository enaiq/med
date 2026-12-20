"use strict";

const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");

function fits(k,n,target,unit) {
  // Exact closed nearest interval, retaining both midpoint ties.
  return 2*Math.abs(unit*k-target*n) <= n;
}

function findNumerators(n,target,unit) {
  return Array.from({length:n+1},(_,k)=>k).filter(k=>fits(k,n,target,unit));
}

const sum = xs => xs.reduce((a,b)=>a+b,0);
const rounded = x => Number(x.toFixed(9));

function erfcSmall(x) {
  // Used only for 2x2 chi-square in this audit, with 0<=x<=1.
  assert(x>=0 && x<=1);
  let term=x, erfSeries=x;
  for(let i=1;i<40;i++) {
    term *= -x*x/i;
    erfSeries += term/(2*i+1);
  }
  return 1-2/Math.sqrt(Math.PI)*erfSeries;
}

function pearson(matrix) {
  const tr=matrix.map(sum);
  const tc=matrix[0].map((_,j)=>sum(matrix.map(row=>row[j])));
  const n=sum(tr);
  let x=0;
  for(let i=0;i<matrix.length;i++) {
    for(let j=0;j<tc.length;j++) {
      const e=tr[i]*tc[j]/n;
      x+=(matrix[i][j]-e)**2/e;
    }
  }
  const df=(tr.length-1)*(tc.length-1);
  assert(df===1 || df===2);
  return {chi2:rounded(x),p:rounded(df===1?erfcSmall(Math.sqrt(x/2)):Math.exp(-x/2))};
}

function run(raw) {
  const a=raw.meng_neurology_2005;
  const x=a.roc_abstract;
  const s=x.dementia.sensitivity_percent;
  const fitsPositive=[];
  let firstAbove=null;
  for(let n=1;n<=100;n++) {
    for(const k of findNumerators(n,s,100)) {
      if(n<=a.symptomatic_group)fitsPositive.push([k,n]);
      else if (firstAbove===null)firstAbove=[k,n];
    }
  }
  assert.deepEqual(firstAbove,[66,67]);
  assert.equal(fitsPositive.length,0);

  const q=raw.wang_neurotrauma_2020;
  const w=q.table1;
  const z=w.treatment_row;
  const reported=z.count_matrix_by_TICS_stratum;
  const displayedPercent=z.percent_matrix_in_tenths;
  const printedTotalByStratum=reported.map(sum);
  assert.equal(sum(printedTotalByStratum),q.outcomes_completed);
  for(const ns of Object.values(w.column_totals_by_printed_frequencies))assert.equal(sum(ns),q.outcomes_completed);

  const integerSolutions=[];
  for(let h=1;h<q.outcomes_completed;h++) {
    const l=q.outcomes_completed-h;
    const row1=findNumerators(h,displayedPercent[0][0],1000).filter(k=>fits(h-k,h,displayedPercent[0][1],1000));
    const row2=findNumerators(l,displayedPercent[1][0],1000).filter(k=>fits(l-k,l,displayedPercent[1][1],1000));
    for(const a of row1)for(const b of row2)integerSolutions.push({stratum_totals:[h,l],matrix:[[a,h-a],[b,l-b]]});
  }
  assert.deepEqual(integerSolutions,[{stratum_totals:[19,48],matrix:[[14,5],[36,12]]}]);

  const chiFromCounts=pearson(reported);
  const chiFromPercentages=pearson(integerSolutions[0].matrix);
  assert.equal(+chiFromCounts.chi2.toFixed(3),z.printed_chi2);
  assert.equal(+chiFromCounts.p.toFixed(3),z.printed_p);

  const c=z.count_matrix_by_TICS_stratum[0][1];
  const printedRate=displayedPercent[0][1];
  const interval=[2000*c/(2*printedRate+1),2000*c/(2*printedRate-1)];
  assert(Math.ceil(interval[0])>Math.floor(interval[1]));

  // Pearson for two score strata and three categories:
  // S=sum(upper_stratum_count_in_category^2 / category_total).
  // Record S as an exact fraction along with both stratum totals.
  const hc=w.Hunt_Hess_conditional_pearson;
  const [aH,bH]=w.column_totals_by_printed_frequencies.Hunt_Hess;
  const n=aH+bH;
  const hChi=n*n/(aH*bH)*(hc.S_num/hc.S_den-aH*aH/n);
  const hP=Math.exp(-hChi/2);
  const pFromPrintedChi=Math.exp(-hc.printed_chi2/2);
  assert.equal(rounded(hChi),1.847120104);
  assert.equal(+pFromPrintedChi.toFixed(3),hc.printed_p);

  return {
    meng_2005_abstract:{
      dementia_threshold:x.dementia.positive_when_less_than,printed_sensitivity_pct:s,case_denominator_upper_bound:a.symptomatic_group,
      feasible_integer_numerator_denominator_pairs:fitsPositive,
      maximum_sensitivity_with_one_or_more_misses_pct:rounded(100*(a.symptomatic_group-1)/a.symptomatic_group),
      first_compatible_denominator_pair:firstAbove,
      first_compatible_rate_pct:rounded(100*firstAbove[0]/firstAbove[1]),
      specificity_checks_if_both_used_52:{
        n:a.healthy_controls,
        dementia_numerators:findNumerators(a.healthy_controls,x.dementia.specificity_percent,100),
        MCI_numerators:findNumerators(a.healthy_controls,x.MCI.specificity_percent,100)
      }
    },
    wang_2020_table1:{
      reported_completed:q.outcomes_completed,
      printed_row_margins:w.column_totals_by_printed_frequencies,
      row_statistics_from_printed_counts:chiFromCounts,
      percentages_from_printed_counts:reported.map((row,i)=>row.map(v=>rounded(100*v/printedTotalByStratum[i]))),
      solutions_to_the_four_printed_percentages:integerSolutions,
      row_statistics_from_percentages:chiFromPercentages,
      denominator_interval_for_printed_pair_6_and_26_3pct:interval.map(rounded),
      Hunt_Hess_standard_3_by_2_Pearson_conditional:{chi2:rounded(hChi),p:rounded(hP),printed_chi2:hc.printed_chi2,printed_p:hc.printed_p,p_implied_by_printed_chi2:rounded(pFromPrintedChi)}
    }
  };
}

const data = JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
process.stdout.write(JSON.stringify(run(data),null,2)+"\n");
