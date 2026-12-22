import {readFileSync} from "node:fs";
const e = JSON.parse(readFileSync(new URL("./evidence.json", import.meta.url), "utf8"));
function verify(e){
const r={endpoints:{},reported_summary_percent:e.china.summary_whole_percent};
for (const [label, pair] of Object.entries(e.five_year_percent_tenths)) {
  const [a,b]=pair.china;
  if(a!==pair.formal[0] || b!==pair.formal[1]) throw Error("Source pairs differ");
  const d=a-b; // tenth-of-a-point units; two 0.05-point errors, conservatively combined
  const lo=(d-1)/10, hi=(d+1)/10;
  const q=e.china.summary_whole_percent;
  r.endpoints[label]={
    difference_pp:d/10, print_limit_pp:[lo,hi], whole_percent_at_center:Math.round(d/10),
    compatible_with_reported_integer:lo<=q+0.5&&hi>=q-0.5
  };
}
if(r.endpoints.OS.difference_pp!==11||r.endpoints.OS.compatible_with_reported_integer||
   r.endpoints.RFS.compatible_with_reported_integer||!r.endpoints.DMFS.compatible_with_reported_integer) throw Error("Expected group check");
return r;
}
process.stdout.write(JSON.stringify(verify(e),null,2)+"\n");
