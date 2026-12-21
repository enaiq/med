'use strict';
const fs=require('node:fs');
const path=require('node:path');
const a=JSON.parse(fs.readFileSync(path.join(__dirname,'inputs.json'),'utf8'));
const raw_bounds=a.standard_positive_raw_item_score_bounds.map(x=>x*a.n_items);
function grid(n,c){
  const lo=(2*c-1)*n, hi=(2*c+1)*n;
  const integers=[];
  for(let s=Math.floor(lo/200);s<=Math.ceil(hi/200);s++)if(lo<=200*s&&200*s<hi)integers.push(s);
  return {n,lower:lo/200,upper:hi/200,integers};
}
const groups=a.groups.map(g=>({stage:g.stage,mean:g.mean_hundredths/100,sd:g.sd_hundredths/100,full_integer_grid:grid(g.n,g.mean_hundredths),below_standard_raw_min:g.mean_hundredths<100*raw_bounds[0]}));
const last=a.groups[a.groups.length-1];
const possible_denominators=[];
for(let n=1;n<=last.n;n++)if(grid(n,last.mean_hundredths).integers.length)possible_denominators.push(n);
let first=1;
while(!grid(first,last.mean_hundredths).integers.length)first++;
console.log(JSON.stringify({raw_bounds,groups,stage_III_eligible_denominators_up_to_table_n:possible_denominators,stage_III_first_eligible_denominator_any_n:first,direction:{study:a.study_printed_direction,reference:a.reference_printed_direction,max_print:a.study_printed_max}},null,2));
