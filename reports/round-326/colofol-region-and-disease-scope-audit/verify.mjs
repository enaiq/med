import {readFileSync} from "node:fs";
const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
const calc=e=>{
  const p=e.primary,w=e.peerReviewedChina,d=e.informationChina;
  const sum=a=>a.reduce((x,y)=>x+y,0);
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  return {
    primaryCountries:p.countries,
    tableCountries:w.countries,
    primaryOnlyCountries:p.countries.filter(c=>!w.countries.includes(c)),
    primaryCenterCount:p.sites,
    randomizedMinusItt:p.randomized-p.itt,
    primaryIttArmsSum:sum(p.arms),
    tableTwoAnatomicCategoryCountsSum:sum(w.siteCountsAsPrinted),
    sampleCountsAgree:[p.itt,w.size,d.size,sum(p.arms),sum(w.siteCountsAsPrinted)].every(n=>n===p.itt),
    informationArmsMatch:same(d.arms,p.arms),
    sameRatePairByField:p.rates.map((a,i)=>same(a,d.rates[i])),
    primaryLabels:p.endpoints,
    informationLabels:d.endpoints
  };
};
console.log(JSON.stringify(calc(e),null,2));
