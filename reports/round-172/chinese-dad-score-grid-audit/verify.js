"use strict";

const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");

const pct = (k,n) => +(100*k/n).toFixed(9);
function grid(printedTenths, maxN) {
  const answers=[];
  for(let n=1;n<=maxN;n++)for(let k=0;k<=n;k++){
    // A printed one-decimal percentage; allow both ties.
    if(2*Math.abs(1000*k-printedTenths*n)<=n)answers.push({k,n,pct:pct(k,n)});
  }
  return answers;
}

function run(x) {
  const a=x.lai_mok_2010, b=x.hk_2025_check;
  const n=a.reported_CDAD_item_count;
  assert.equal(x.validated_CDAD.items,n);
  const [pMin,pMax]=a.observed_min_max_in_tenths;
  const lower=grid(pMin,n), upper=grid(pMax,n);
  let below={k:0,n:1}, above={k:1,n:1};
  for(let d=1;d<=n;d++)for(let k=0;k<=d;k++){
    if(4*k<=d&&k*below.n>below.k*d)below={k,n:d};
    if(4*k>d&&k*above.n<above.k*d)above={k,n:d};
  }
  const first=grid(pMin,167)[0];
  assert.equal(lower.length,0);
  assert.deepEqual(upper.map(v=>[v.k,v.n]),[[26,29],[35,39]]);
  assert.deepEqual(below,{k:1,n:4});
  const [k0,n0]=x.test_inputs.published_range_lower_one_step_benchmark;
  assert.deepEqual(above,{k:k0,n:n0});
  assert.equal(grid(pMin,166).length,0);
  assert.deepEqual([first.k,first.n],[42,167]);
  const [q1,med,q3]=b.CDAD_values_in_tenths;
  const median=grid(med,n);
  const lowerQ=grid(q1,n);
  const upperQ=grid(q3,n);
  const [m1,m2]=x.test_inputs.two_valid_fractions_for_midpoint_example;
  const q3Mid=50*(m1[0]/m1[1]+m2[0]/m2[1]);
  const mNumerator=m1[0]*m2[1]+m2[0]*m1[1];
  const mDenominator=2*m1[1]*m2[1];
  assert(m1[1]<=n&&m2[1]<=n);
  assert(2*Math.abs(1000*mNumerator-q3*mDenominator)<=mDenominator);
  assert.deepEqual(median.map(v=>[v.k,v.n]),[[13,36]]);
  assert.equal(upperQ.length,0);
  return {
    maximum_applicable_item_count:n,
    reported_min:{pct:pMin/10,closed_rounding_window:[pMin/10-0.05,pMin/10+0.05].map(z=>+z.toFixed(2)),candidate_scores:lower},
    neighbours:{at_25:{...below,pct:pct(below.k,below.n)},next_above_25:{...above,pct:pct(above.k,above.n)}},
    first_compatible_fraction_without_47_bound:first,
    reported_max:{pct:pMax/10,candidate_scores:upper},
    independent_quantile_control:{
      group_size_printed:b.total_cohort_n,
      lower_quartile_printed_pct:q1/10,
      lower_quartile_single_score_candidates:lowerQ,
      median_printed_pct:med/10,
      median_single_score_candidates:median,
      upper_quartile_printed_pct:q3/10,
      upper_quartile_single_score_candidates:upperQ,
      illustrative_midpoint_fractions:[m1,m2],
      illustrative_midpoint_pct:+q3Mid.toFixed(9)
    }
  };
}

const input=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
process.stdout.write(JSON.stringify(run(input),null,2)+"\n");
