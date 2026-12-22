"use strict";
function check(e) {
  const {north,meeting,later} = e.sou;
  const b = north.body, v = b.rates_pct;
  const same = (x,y) => JSON.stringify(x)===JSON.stringify(y);
  const rr = (a,z)=>100*(z-a)/z;
  const crude = rr(...v);
  const nearest_rounding_bounds = [rr(v[0]+0.5,v[1]-0.5),rr(v[0]-0.5,v[1]+0.5)];
  if (!same(v,meeting.rates_pct) || b.p_between_groups!==meeting.p_between_groups ||
      b.p_relative_reduction_threshold!==meeting.p_relative_reduction_threshold ||
      b.operator!=="<" || meeting.operator!==b.operator ||
      b.threshold_pct!==meeting.threshold_pct ||
      north.opening_reduction_pct!==b.threshold_pct ||
      north.closing_reduction_pct!==b.threshold_pct ||
      nearest_rounding_bounds[1]>=b.threshold_pct) {
    throw new Error("刊载字段对位失败");
  }
  return {same_meeting_rates:v, group_difference_p:b.p_between_groups,
          threshold_related_p:b.p_relative_reduction_threshold,
          relative_reduction_pct:Number(crude.toFixed(2)),
          rounding_bounds_pct:nearest_rounding_bounds.map(x=>Number(x.toFixed(2))),
          later_version:{rates_pct:later.rates_pct,p:later.p_between_groups}};
}
if (typeof require==="function" && typeof module!=="undefined" && require.main===module){
 const fs=require("node:fs"), p=require("node:path");
 console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(p.join(__dirname,"evidence.json"),"utf8"))),null,2));
}
