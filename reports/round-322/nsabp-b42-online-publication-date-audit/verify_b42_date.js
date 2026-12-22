"use strict";
function check(x){
  const n=x.fields.hospital,a=x.fields.author;
  const days=(y,m)=>new Date(Date.UTC(y,m,0)).getUTCDate();
  const valid=([y,m,d])=>m>=1&&m<=12&&d>=1&&d<=days(y,m);
  const idsMatch=JSON.stringify(n.randomizedArms)===JSON.stringify(a.randomizedArms)
    &&n.availableFollowup===a.availableFollowup&&n.dfsP===a.dfsP;
  if(!idsMatch||valid(n.statedOnline)||!valid(a.online)||!valid(n.carrierDate))throw Error("Date or publication-field check failed");
  return {days_in_month:days(...n.statedOnline.slice(0,2)),hospital_cited_date_valid:valid(n.statedOnline),
    author_online_date_valid:valid(a.online),same_source_counts_and_p:idsMatch,
    randomized_total:a.randomizedArms.reduce((s,v)=>s+v,0),available_followup:a.availableFollowup};
}
if(typeof module!=="undefined"&&require.main===module){
 const fs=require("node:fs"),path=require("node:path");
 process.stdout.write(JSON.stringify(check(JSON.parse(fs.readFileSync(path.join(__dirname,"evidence.json"),"utf8"))),null,2)+"\n");
}
