"use strict";

// Reproduce R170 from published aggregate print values, offline.
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");

function matches(n, target, decimals = 0, mode = "nearest_closed") {
  const scale = 10 ** decimals;
  const units = 100 * scale;
  const out = [];
  for (let k = 0; k <= n; k += 1) {
    const z = k * units;
    let ok;
    if (mode === "nearest_closed") {
      // Include both midpoint ties; a conservative nearest-rounding window.
      ok = 2 * Math.abs(z - target * n) <= n;
    } else if (mode === "truncate") {
      ok = target * n <= z && z < (target + 1) * n;
    } else if (mode === "double_nearest_half_up") {
      // For integer percentages: first round to 1 decimal, then to units.
      const tenths = Math.floor((20 * z + n) / (2 * n));
      ok = Math.floor((tenths + 5) / 10) === target;
    } else {
      throw new Error("unknown rounding mode");
    }
    if (ok) out.push(k);
  }
  return out;
}

const rate = (k, n) => +(100 * k / n).toFixed(8);

function run(input) {
  const { groups, table1, roc, cited_2019_AD_vs_healthy: ad } = input;
  assert.equal(groups.mild_bvftd + groups.moderate_severe_bvftd, groups.all_bvftd);
  assert.equal(groups.healthy + groups.all_bvftd, groups.completed);
  const quantileCells = [];
  function quantile(variable, group, [median, q1, q3]) {
    quantileCells.push({ variable, group, median, q1, q3, q1_to_median_gap: q1 - median, ordered: q1 <= median && median <= q3 });
  }
  for (const variable of ["mbi_c_total", "mbi_c_impulse_dyscontrol"]) {
    table1[variable].forEach((r, i) => quantile(variable, table1.columns[i], r));
  }
  for (const [variable, triplet] of Object.entries(table1.other_mbi_c_domains_all_bvftd)) {
    quantile(variable, "all_bvftd", triplet);
  }
  const rocCells = [];
  for (const instrument of ["MBI-C", "NPI-Q", "FBI"]) {
    for (const group of ["all_bvftd", "mild_bvftd"]) {
      const [cutoff, se, sp] = roc[instrument][group];
      for (const [measure, pct, n] of [["sensitivity", se, groups[group]], ["specificity", sp, groups.healthy]]) {
        const candidate_numerators = matches(n, pct);
        rocCells.push({ instrument, group, cutoff, measure, pct, n, candidate_numerators });
      }
    }
  }
  const abstract_numerator = matches(groups.healthy, roc.abstract_mbi_c.specificity_pct);
  const body_numerator = matches(groups.healthy, roc["MBI-C"].all_bvftd[2]);
  const npi = rocCells.find(c => c.instrument === "NPI-Q" && c.group === "all_bvftd" && c.measure === "sensitivity");
  const feasibleSubsetSizes = [];
  for (let n = 1; n <= npi.n; n += 1) {
    const candidate_numerators = matches(n, npi.pct);
    if (candidate_numerators.length) feasibleSubsetSizes.push({ n, candidate_numerators });
  }
  const se_ad = matches(ad.n_AD, ad.sensitivity_hundredths_of_pct, 2);
  const sp_ad = matches(ad.n_healthy, ad.specificity_hundredths_of_pct, 2);
  const badQuantiles = quantileCells.filter(c => !c.ordered);
  const badROC = rocCells.filter(c => c.candidate_numerators.length === 0);
  assert.equal(badQuantiles.length, 1);
  assert.equal(badQuantiles[0].variable, "mbi_c_impulse_dyscontrol");
  assert.equal(badQuantiles[0].group, "all_bvftd");
  assert.equal(badQuantiles[0].q1_to_median_gap, 1);
  assert.equal(badROC.length, 1);
  assert.equal(badROC[0], npi);
  assert.deepEqual(abstract_numerator, [67]);
  assert.deepEqual(body_numerator, [68]);
  assert.deepEqual(matches(npi.n, npi.pct, 0, "truncate"), []);
  assert.deepEqual(matches(npi.n, npi.pct, 0, "double_nearest_half_up"), []);
  assert.deepEqual(feasibleSubsetSizes.at(-1), { n: 46, candidate_numerators: [43] });
  assert.deepEqual(se_ad, [40]);
  assert.deepEqual(sp_ad, [43]);
  return {
    table1_quantiles: {checked:quantileCells.length, ordered:quantileCells.length-badQuantiles.length, rows:quantileCells},
    same_mbi_c_threshold_specificity: {
      cutoff:roc.abstract_mbi_c.cutoff,n_healthy:groups.healthy,
      abstract:{printed_pct:roc.abstract_mbi_c.specificity_pct,candidate_numerators:abstract_numerator,actual_pct:rate(abstract_numerator[0],groups.healthy)},
      results_table2_discussion:{printed_pct:roc["MBI-C"].all_bvftd[2],candidate_numerators:body_numerator,actual_pct:rate(body_numerator[0],groups.healthy)}
    },
    table2_rates: {checked:rocCells.length,compatible:rocCells.length-badROC.length,rows:rocCells},
    npi_q_all_bvftd_93: {
      full_n: npi.n,
      nearest_lower_and_upper_pct: [rate(48,npi.n),rate(49,npi.n)],
      truncate_at_full_n: matches(npi.n,npi.pct,0,"truncate"),
      double_nearest_half_up_at_full_n: matches(npi.n,npi.pct,0,"double_nearest_half_up"),
      feasible_effective_n_candidates:feasibleSubsetSizes,
      max_feasible_n:feasibleSubsetSizes.at(-1).n
    },
    cited_2019_ad_vs_healthy_positive_control: {
      cutoff_printed:ad.cutoff_printed,
      sensitivity:{n:ad.n_AD,candidate_numerators:se_ad,actual_pct:rate(se_ad[0],ad.n_AD)},
      specificity:{n:ad.n_healthy,candidate_numerators:sp_ad,actual_pct:rate(sp_ad[0],ad.n_healthy)}
    }
  };
}

const input = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
process.stdout.write(JSON.stringify(run(input), null, 2) + "\n");
