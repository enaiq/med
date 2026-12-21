import {readFileSync} from 'node:fs';

function verify(x) {
  const S=x.sources.sub,M=x.sources.mother,C=x.sources.domestic;
  const sum=a=>a.reduce((t,k)=>t+k,0);
  const assert=(t,msg)=>{if(!t)throw Error(msg)};
  function grid(n,q){return Array.from({length:n+1},(_,k)=>k).filter(k=>2000*k>=(2*q-1)*n&&2000*k<(2*q+1)*n)}
  const main=grid(S.randomized,S.mainPercentTenths);
  const controls=S.numericControls.map(v=>({...v,possibleCounts:grid(v.denom,v.percentTenths)}));
  assert(sum(S.randomizedArmCounts)===S.randomized&&sum(S.safetyArmCounts)===S.randomized&&S.randomizedArmCounts[0]!==S.safetyArmCounts[0],"published randomized and safety roles");
  assert(sum(M.randomizedArmCounts)===M.randomized&&M.minimumAge===18,"global count and adult criterion");
  assert(C.refs[7]===x.studies.mother.doi&&C.refs[8]===x.studies.sub.doi,"formal dual citations");
  assert(main.length===0&&controls.every(v=>v.possibleCounts.length===1),"conditional grids and positive controls");
  const floorCount=Math.floor(S.randomized*S.mainPercentTenths/1000);
  return {packet:x.packet,denominatorCondition:S.randomized,printedPercent:S.mainPercentTenths/10,matchingCounts:main,nearestAdjacentCounts:[floorCount,floorCount+1].map(count=>({count,exactPercent:100*count/S.randomized,roundedPercent:Math.floor((2000*count+S.randomized)/(2*S.randomized))/10})),conditionalControls:controls,randomizedArmCounts:S.randomizedArmCounts,safetyArmCounts:S.safetyArmCounts,globalRandomized:M.randomized,referenceNumbers:[7,8]};
}

const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(evidence),null,2)+'\n');
