'use strict';
const fs = require('node:fs');
const path = require('node:path');
const a = JSON.parse(fs.readFileSync(path.join(__dirname, 'inputs.json'), 'utf8'));
const grid = a.pan_da_rows.map(({arm,stage,n,mean_hundredths:m})=>{
  const lo=(2*m-1)*n, hi=(2*m+1)*n;
  const integers=[], closed=[];
  for(let k=Math.floor(lo/200); k<=Math.ceil(hi/200); k++){
    if(lo<=200*k && 200*k<hi) integers.push(k);
    if(lo<=200*k && 200*k<=hi) closed.push(k);
  }
  return {arm,stage,n,mean:m/100,sum_window:[lo/200,hi/200],compatible_integer_totals:integers,closed_window_totals:closed};
});
const age_bounds = a.age_rows.map(({arm,n,mean_hundredths:m,sd_hundredths:s})=>({
  arm,n,population_sd_conservative_lower_bound:Number(((m-0.5-(s+0.5)*Math.sqrt(n-1))/100).toFixed(8))
}));
const group_pct = a.event_counts.map(({arm,n,events,printed_pct})=>({arm,n,events,computed_pct:100*events/n,printed_pct}));
const population_flow = {initial:a.assigned_count.A+a.assigned_count.B,early_excluded:a.explicitly_reported_B_excluded,listed_final:a.analyzed_count.A+a.analyzed_count.B};
console.log(JSON.stringify({grid,age_bounds,group_pct,population_flow,printed_labels:a.printed_labels},null,2));
