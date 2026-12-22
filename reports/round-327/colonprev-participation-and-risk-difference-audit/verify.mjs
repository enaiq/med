import {readFileSync} from "node:fs";
const e=JSON.parse(readFileSync(new URL("./evidence.json",import.meta.url),"utf8"));
const calc=e=>{
  const sum=a=>a.reduce((x,y)=>x+y,0);
  const pct=(a,b)=>Math.round((a*1000)/b)/10;
  const inside=(x,a)=>a[0]<=x&&x<=a[1];
  return {
    groups:e.media.groups.map((g,i)=>({
      label:e.media.armOrder[i],partsTotal:sum(g.parts),printedNumerator:g.parenthetical,
      roundedFromParts:pct(sum(g.parts),g.n),roundedFromParenthetical:pct(g.parenthetical,g.n),
      printedPct:g.printedPct,matchesPrimaryN:g.n===e.primary.arms[i],
      matchesPrimaryPct:g.printedPct===e.primary.participationPct[i]
    })),
    mediaPointInside:inside(e.media.riskDifference,e.media.ci95),
    primaryPointInside:inside(e.primary.riskDifference,e.primary.ci95),
    samePrintedPoint:e.media.riskDifference===e.primary.riskDifference,
    samePrintedRisks:e.media.risks.every((x,i)=>x===e.primary.risks[i])
  };
};
console.log(JSON.stringify(calc(e),null,2));
