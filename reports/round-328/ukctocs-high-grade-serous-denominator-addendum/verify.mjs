import {readFileSync} from "node:fs";
const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
const calc=e=>{
 const c=e.institutionChina,a=e.author2023;
 const pct=(n,d)=>100*n/d;
 const sum=xs=>xs.reduce((s,x)=>s+x,0);
 const metrics=(n,d)=>[Number(pct(n,d).toFixed(4)),Number(pct(n,d).toFixed(1))];
 return {
   chinaLater:metrics(c.noScreenCases,c.noScreenDenominatorInCaseSentence),
   chinaEarlier:metrics(c.noScreenCases,c.listedArms[2]),
   author:metrics(a.noScreenCases,a.noScreenDenominator),
   positiveControl:metrics(c.positiveControlCases,c.positiveControlDenominator),
   groupSum:sum(c.listedArms),
   groupSumAndSourceAlign:sum(c.listedArms)===c.eligible&&a.eligible===c.eligible&&a.listedArms.every((x,i)=>x===c.listedArms[i]),
   sameNumerator:c.noScreenCases===a.noScreenCases
 };
};
console.log(JSON.stringify(calc(e),null,2));
