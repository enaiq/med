"use strict";
const fs = require("node:fs");
const path = require("node:path");
const I = JSON.parse(fs.readFileSync(path.join(__dirname, "inputs.json"), "utf8"));
const {rows} = I.china;
const integerFromHundredths = (x) => {
  if (!/^\d+\.\d{2}$/.test(x)) throw Error("expected printed two-decimal string");
  return Number(x.replace(".", ""));
};
function window(mean, n) {
  const q = integerFromHundredths(mean);
  // Raw sum belongs to [lo/200,hi/200); all arithmetic for the test is integral.
  const lo = (2*q-1)*n, hi = (2*q+1)*n;
  const x = Math.ceil(lo/200), y = Math.ceil(hi/200)-1;
  return {lower_inclusive:lo/200,upper_exclusive:hi/200,
          compatible_sums:Array.from({length:Math.max(0,y-x+1)},(_,i)=>x+i)};
}
const fits=(m,n)=> window(m,n).compatible_sums.length>0;
const allowed=(rr)=>Array.from({length:50},(_,i)=>i+1).filter(n=>rr.every(r=>fits(r.mean,n)));
const asInt = rows.map(r=>integerFromHundredths(r.mean));
const out = {
 audited_cells: rows.map(r=>({...r,possible_sum_window:window(r.mean,r.n)})),
 compatible_common_effective_n_up_to_50: {
  observation_both_times: allowed(rows.filter(r=>r.group==="observation")),
  all_four_cells: allowed(rows)
 },
 displayed_mean_differences: {
  observation_after_minus_before:(asInt[1]-asInt[0])/100,
  control_after_minus_before:(asInt[3]-asInt[2])/100,
  observation_minus_control_after:(asInt[1]-asInt[3])/100
 },
 normal_endpoint_in_independent_validation:I.flemish_validation_for_direction.normal_endpoint
};
if (out.audited_cells.map(r=>r.possible_sum_window.compatible_sums.join(",")).join("|") !== "||1341|958") throw Error("published checkpoints");
if (out.compatible_common_effective_n_up_to_50.all_four_cells.join(",") !== "38") throw Error("common-n checkpoint");
console.log(JSON.stringify(out,null,2));
