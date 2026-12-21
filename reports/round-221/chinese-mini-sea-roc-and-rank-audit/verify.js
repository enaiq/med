"use strict";
const fs=require("node:fs");
const path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
const {bvFTD:b,AD:a,controls:c}=x.n;
const N=b+a+c;
const near=(v,p,d)=>Math.abs(v-p)<(0.5*10**-d-1e-14);
const pgrid=(d,p,digits,by)=>Array.from({length:d*by+1},(_,k)=>k/by)
 .filter(v=>near(v/d,p,digits));
const evidenceAUC={
  bvFTD_controls_pairs:b*c,
  bvFTD_AD_pairs:b*a,
  tableControlsWinCount:pgrid(b*c,x.bvFTD_vs_controls.table,x.aucPrecision,2),
  proseControlsWinCount:pgrid(b*c,x.bvFTD_vs_controls.results,x.aucPrecision,2),
  ADPositiveControlWinCount:pgrid(b*a,x.bvFTD_vs_AD.table,x.aucPrecision,2)
};
const rates=x.diagnosticRows.map(z=>({label:z.label,se:pgrid(b,z.sensitivity,3,1),sp:pgrid(x.n[z.negative],z.specificity,3,1)}));
const Z=x.rankComparisons.absoluteZ, d=x.rankComparisons.precision, w=.5*10**-d;
const abs=[Z.bvFTD_vs_AD,Z.bvFTD_vs_controls,Z.AD_vs_controls];
const weights=[Math.sqrt(1/b+1/a),Math.sqrt(1/b+1/c),Math.sqrt(1/a+1/c)];
const H=z=>((b+a)*z[0]**2+(b+c)*z[1]**2+(a+c)*z[2]**2)/N;
const target=x.rankComparisons.overallH;
const anchor=[abs[0],(abs[0]*weights[0]+abs[2]*weights[2])/weights[1],abs[2]];
const factor=Math.sqrt(target/H(anchor));
const trial=anchor.map(v=>v*factor);
const commonRank={
 absZ:abs,
 printedCenterRankClosure:{
  direct:abs[1]*weights[1],
  viaAD:abs[0]*weights[0]+abs[2]*weights[2],
  maxAbsResidualDueToRounding:w*weights.reduce((s,v)=>s+v,0)
 },
 HFromPrintedCenters:H(abs),
 HEnclosingRange:[H(abs.map(v=>v-w)),H(abs.map(v=>v+w))],
 simultaneousWitness:{Z:trial,H:H(trial),closure:trial[1]*weights[1]-trial[0]*weights[0]-trial[2]*weights[2]}
};
if(evidenceAUC.tableControlsWinCount.join(",")!=="650.5,651"||evidenceAUC.proseControlsWinCount.join(",")!=="652.5,653"||evidenceAUC.ADPositiveControlWinCount.join(",")!=="514,514.5")throw Error("AUC grids");
if(rates.some(z=>z.se.length!==1||z.sp.length!==1))throw Error("rate controls");
if(!trial.every((v,i)=>near(v,abs[i],d))||!near(commonRank.simultaneousWitness.H,target,d)||Math.abs(commonRank.simultaneousWitness.closure)>1e-12)throw Error("common ranks formula");
console.log(JSON.stringify({evidenceAUC,rates,commonRank},null,2));
