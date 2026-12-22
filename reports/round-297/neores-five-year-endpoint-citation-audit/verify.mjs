import fs from 'node:fs';
function verify(d){
  const c=d.domestic,a=d.long_followup;
  const same=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
  const exact_reference=c.ref_number===17 && c.ref_doi===a.doi;
  const same_5yr_quantities=same(c.endpoint_percent,a.endpoint_percent) && c.endpoint_p===a.endpoint_p && c.endpoint_time_years===a.endpoint_time_years;
  const same_os=same(c.os_5y_percent,a.os_5y_percent) && c.os_p===a.os_p;
  const signed_pp=a.endpoint_percent.map((x,i)=>Number((c.endpoint_percent[i]-x).toFixed(5)));
  if(!exact_reference||!same_5yr_quantities||!same_os||!same(signed_pp,[0,0])||
     c.trial_participants_n!==181||c.trial_participants_n!==a.trial_participants_n||
     c.endpoint_label!=="5年无病生存率"||a.endpoint_label!=="five-year progression-free survival")throw Error('Printed fields not reproduced');
  return {exact_reference,domestic_endpoint:c.endpoint_label,author_endpoint:a.endpoint_label,trial_n:a.trial_participants_n,
    five_year_endpoint_percent:a.endpoint_percent,endpoint_p:a.endpoint_p,signed_pp,
    five_year_os_control:a.os_5y_percent,os_p:a.os_p};
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
console.log(JSON.stringify(verify(d),null,2));
