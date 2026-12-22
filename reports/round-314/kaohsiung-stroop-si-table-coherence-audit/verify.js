'use strict';
const fs = require('node:fs');
const path = require('node:path');
const input = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const p = x => Number(x.toFixed(3));
const scale = x => p(x / 100);
const options = (x, h) => [scale(x - h), scale(x + h)];
const rows = {};
for (const [group, x] of Object.entries(input.groups)) {
  const si2 = x.C - x.CW;
  const contrast = (one,two) => [p(Math.max(one[0],two[0])),p(Math.min(one[1],two[1]))];
  const test = (one,two) => {
    const z = contrast(one,two);
    return z[0] <= z[1];
  };
  rows[group] = {
    n_printed_in_both_tables:input.bothRowsLabelNPerGroup,
    SI1_table1_CW:scale(x.CW), SI1_table3:scale(x.SI1),
    SI1_gap_printed_1_minus_3:scale(x.CW - x.SI1),
    SI1_rounding_intervals_compatible:test(options(x.CW,0.5),options(x.SI1,0.5)),
    SI2_table1_difference:scale(si2), SI2_table3:scale(x.SI2),
    SI2_difference_rounding_interval:options(si2,1),
    SI2_table3_rounding_interval:options(x.SI2,0.5),
    SI2_rounding_intervals_compatible:test(options(si2,1),options(x.SI2,0.5))
  };
}
console.log(JSON.stringify(rows,null,2));
