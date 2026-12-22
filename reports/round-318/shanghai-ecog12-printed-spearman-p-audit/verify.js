'use strict';
const fs = require('node:fs');
const path = require('node:path');
const x = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
function integrate(f, a, b, parts) {
  const h = (b - a) / parts;
  let sum = f(a) + f(b);
  for (let i = 1; i < parts; i++) sum += (i % 2 ? 4 : 2) * f(a + i*h);
  return sum*h/3;
}
const df = x.n_in_table2_heading - 2;
const pLimit = 0.5 * 10**(-x.printed_p_decimals);
const rHalf = 0.5 * 10**(-x.printed_r_decimals);
const f = theta => Math.cos(theta)**(df-1);
function pTwo(r, nmesh) {
  return integrate(f, Math.asin(Math.abs(r)), Math.PI/2, nmesh) /
    integrate(f, 0, Math.PI/2, nmesh);
}
function tidy(v) { return Number(v.toPrecision(10)); }
const out = x.rows.map(({id,r,printed_p}) => {
  const a = pTwo(r,8192), lo = pTwo(r+rHalf,8192), hi = pTwo(r-rHalf,8192);
  if (Math.abs(a - pTwo(r,4096)) > 3e-11) throw Error('nonconvergent');
  return {id,r,printed_p,t:tidy(r*Math.sqrt(df/(1-r*r))),
    two_sided_approx_p:tidy(a),p_interval:r===0?[tidy(lo),1]:[tidy(lo),tidy(hi)],
    entire_interval_rounds_to_000:hi < pLimit,
    no_value_in_interval_rounds_to_000:lo >= pLimit};
});
console.log(JSON.stringify({method:'asymptotic two-sided t comparison for printed rank correlation',df,
  threshold_for_nearest_three_decimal_display_000:pLimit,rows:out},null,2));
