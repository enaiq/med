"use strict";
const fs=require("node:fs"),path=require("node:path");
const d=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8")).table;
const n=d.nCases, c=d.nControls;
function window(h,n){return [(2*h-1)*n/200,(2*h+1)*n/200];}
function totals(h,n,units){
 let lo=(2*h-1)*n*units,hi=(2*h+1)*n*units, arr=[];
 for(let k=Math.ceil(lo/200);200*k<hi;k++)arr.push(k/units);
 return arr;
}
const cognition=Object.fromEntries(Object.entries(d.cognitiveMeanHundredths).map(([key,m])=>{
 const size=key.startsWith("case")?n:c;return [key,{n:size,totalWindow:window(m,size),totalCandidates:totals(m,size,1)}];
}));
const mmseOneFewer=totals(d.cognitiveMeanHundredths.caseMMSE,n-1,1);
const grids=Object.fromEntries(Object.entries(d.cdrCaseMeanHundredths).map(([k,v])=>[k,totals(v,n,2)]));
const matches=grids.SB6.flatMap(a=>grids.BEHAV.flatMap(b=>grids.LANG.flatMap(e=>grids.SB8.filter(f=>a+b+e===f).map(f=>[a,b,e,f]))));
const center=d.ageMeansHundredths;
const ageDifference=[(center.tableAge-center.onsetAge-1)/100,(center.tableAge-center.onsetAge+1)/100];
const duration=window(center.duration,1);
const gap=+(duration[0]-ageDifference[1]).toFixed(12);
if(cognition.caseMMSE.totalCandidates.length!==0||mmseOneFewer.join(",")!=="981")throw Error("case MMSE");
if([cognition.controlMMSE,cognition.caseMoCA,cognition.controlMoCA].map(z=>z.totalCandidates.join(",")).join("|")!=="1705|632|1517")throw Error("cognition control");
if(matches.length!==1||matches[0].join(",")!=="412.5,114,57,583.5")throw Error("SB8 control");
if(gap!==.095)throw Error("age-window condition");
console.log(JSON.stringify({cognition,mmseOneFewer,expandedCDR:{grids,additiveMatches:matches},age:{ageDifference,duration,gap}},null,2));
