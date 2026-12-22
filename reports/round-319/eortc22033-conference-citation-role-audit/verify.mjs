import {readFileSync} from "node:fs";
const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
function verify(e){
const x=e.chinese.cited_reference;
const m=/^10\.1200\/JCO\.(\d{4})\.(\d+)\.(\d+)_suppl\.(\d+)$/i.exec(e.asco.doi);
if(!m) throw Error("ASCO reference slot");
const [year,volume,issue_suppl,abstract_id]=m.slice(1).map(Number);
const a=e.eortc;
const sum=a.randomized_by_group.reduce((u,v)=>u+v,0);
if(x.study!==a.study || sum!==a.randomized_total || sum!==e.chinese.reported_randomized_total ||
   x.year!==year || x.volume!==volume || x.issue===issue_suppl || abstract_id!==2007) throw Error("identity or slot");
return {
  printed:{year:x.year,volume:x.volume,issue:x.issue,pages:x.pages},
  formal_citation_slot:{year,volume,supplement_issue:issue_suppl,abstract:abstract_id},
  same_trial_number:x.study===a.study,
  same_printed_year_and_volume:true,
  separate_slot:true,
  randomized:{reported_Cn_total:e.chinese.reported_randomized_total, EORTC_groups:a.randomized_by_group, EORTC_total:sum}
};
}
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
