import {readFileSync} from "node:fs";
const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
function verify(e){
const c=e.current_cn,a=e.conference,p=e.original;
const C=c.current_followup_months,H=c.historical_followup_months;
const same=(x,y)=>x.median===y.median&&x.label===y.label&&x.interval.every((v,i)=>v===y.interval[i]);
const totals=p.randomized_arms.reduce((u,v)=>u+v,0);
if(c.authors_abstract_number!==a.abstract_number||!same(C,a.current_followup_months)||
   !same(H,a.historical_followup_months)||!H.interval.every((v,i)=>v===C.interval[i])||
   p.followup_months.label===H.label||p.followup_months.median!==H.median||totals!==c.analysis_total||
   totals!==a.intent_to_treat_total) throw Error("Mismatch of supported fields");
const placement=(x)=>x.interval[0]<=x.median&&x.median<=x.interval[1];
const gap=(Math.round(H.interval[0]*10)-Math.round(H.median*10))/10;
if(!placement(C)||placement(H)||!placement(p.followup_months)||gap!==30.5)throw Error("Interval comparisons");
return {
  randomized_2013_total:totals,
  abstract_2015_itt_total:c.analysis_total,
  followup_current_2015_inside_published_CI:placement(C),
  followup_early_2015_position_inside_published_CI:placement(H),
  distance_to_printed_lower_value_months:gap,
  original_2013:{median_months:p.followup_months.median,interval_label:p.followup_months.label,range:p.followup_months.interval}
};
}
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
