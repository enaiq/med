import fs from 'node:fs';
function verify(d){
  const a=d.domestic.rows,b=d.author_2021.rows,c=d.author_2023_control;
  const m=new Map(b.map(x=>[x.id,x]));
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const x=a.map(v=>({group:v.id,n:v.analysis_n,domestic_pct:v.three_year_os_pct,author_2021_pct:m.get(v.id).three_year_os_pct,difference_pp:v.three_year_os_pct-m.get(v.id).three_year_os_pct}));
  const n=a.reduce((s,y)=>s+y.analysis_n,0);
  const death_sum=b.reduce((s,y)=>s+y.deaths,0);
  const row_values_identical_before_aligning=same(a.map(y=>y.three_year_os_pct),b.map(y=>y.three_year_os_pct));
  if(!row_values_identical_before_aligning||!same(x.map(y=>y.difference_pp),[-1,1])||
     !a.every(y=>m.get(y.id).analysis_n===y.analysis_n)||n!==d.author_2021.analysis_n||n!==c.analysis_n||
     death_sum!==d.author_2021.number_of_deaths) throw Error('Printed roles differ from fixture');
  return {aligned_2021_rows:x,death_sum,row_values_identical_before_aligning,analysis_total:n,
    published_randomized_total:d.author_2021.randomized_n,distinct_2023_control:c.archived_three_year_os_pct};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
