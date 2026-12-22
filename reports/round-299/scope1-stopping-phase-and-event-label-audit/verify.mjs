import fs from 'node:fs';
function verify(e){
  const a=e.initial,b=e.domestic,l=e.later;
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const n=a.randomized_n.reduce((s,v)=>s+v,0);
  const pct=(x,y,k)=>Number((x/y*100).toFixed(k));
  const rows=Object.keys(a.events_pct).map(k=>({event:k,domestic:b.events_pct[k],author:a.events_pct[k],ordinary_pct:a.events_counts[k].map((x,i)=>pct(x,a.randomized_n[i],0))}));
  const pair=rows.slice(0,2),controls=rows.slice(2);
  const phase2_frac=a.failure_free_count.map((x,i)=>pct(x,a.failure_free_n[i],1));
  if(!same(a.design_phases,b.design_phases)||b.stopping_stage_print!==3||a.last_phase_reached!==2||a.phase3_continued||l.last_phase_reached!==2||
    ![a.randomized_total,b.randomized_total,l.randomized_total].every(x=>x===n)||!same(a.randomized_n,b.randomized_n)||
    !same(pair[0].domestic,pair[1].author)||!same(pair[1].domestic,pair[0].author)||
    rows.some(r=>!same(r.author,r.ordinary_pct))||controls.some(r=>!same(r.domestic,r.author))||
    !same(phase2_frac,a.failure_free_print_percent))throw Error('Unexpected printed field');
  return {common_design:a.design_phases,domestic_literal_stopping_phase:b.stopping_stage_print,author_stopping_phase:a.last_phase_reached,
    randomized_total:n,phase2_24_week_rates_pct:phase2_frac,event_rows:rows};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
