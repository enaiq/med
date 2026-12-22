// Run node verify.mjs > results.json.
// Published group aggregates only. No participant pairing or classification is estimated.
const n=1542;
const table4=[
  {name:"总组",discharge:1.02,month3:1.08},
  {name:"年龄层甲",discharge:1.08,month3:1.15},
  {name:"年龄层乙",discharge:.96,month3:1.02},
  {name:"女性",discharge:.92,month3:1.00},
  {name:"男性",discharge:1.05,month3:1.11},
  {name:"严重度层甲",discharge:1.04,month3:1.09,discussionPrinted:.05},
  {name:"严重度层乙",discharge:.99,month3:1.07,discussionPrinted:.08},
];
const twoSidedZTail=z=>{
 const n=8192, hi=12, h=(hi-z)/n, f=t=>Math.sqrt(2/Math.PI)*Math.exp(-t*t/2);
 let area=f(z)+f(hi);
 for(let i=1;i<n;i++)area+=(i%2?4:2)*f(z+i*h);
 return area*h/3;
};
const cutoff=1.959963984540054;
const d=x=>Number(x.toFixed(12));
const directions=table4.map(r=>{
 const change=r.month3-r.discharge;
 return {...r,month3MinusDischarge:d(change),dischargeMinusMonth3:d(-change),
   roundingWidthForDifference:.01, month3MinusDischargeConservativeBounds:[d(change-.01),d(change+.01)]};
});
const table2={adjustedHR:.92,low:.87,high:.98,printedP:.0009};
const rounding={pointLower:.915,pointUpper:.925,ciLowUpper:.875,ciHighLower:.975,printedPUpper:.00095};
const SEmin=Math.log(rounding.ciHighLower/rounding.ciLowUpper)/(2*cutoff);
const absZmax=-Math.log(rounding.pointLower)/SEmin;
const Pmin=twoSidedZTail(absZmax);
const printedSpanSE=Math.log(table2.high/table2.low)/(2*cutoff);
const PfromPrinted=twoSidedZTail(-Math.log(table2.adjustedHR)/printedSpanSE);
if(!directions.every(r=>r.month3MinusDischargeConservativeBounds[0]>0) ||
   directions.some(r=>r.discussionPrinted!==undefined && r.discussionPrinted!==r.month3MinusDischarge) ||
   Pmin<=rounding.printedPUpper) throw Error("publication-field calculations");
const table3composite={count:50,pct:3.37},discussionCompositePct=3.77;
console.log(JSON.stringify({cohortPublished:{n,ischemic:1387,tia:155},
 table4:{n,directions},
 composite:{timeWindow:"3 months to 1 year",table3:table3composite,discussionPct:discussionCompositePct,
   differencePercentagePoints:d(discussionCompositePct-table3composite.pct),
   separateFromOnsetToOneYearTable2:{count:110,pct:7.13}},
 conditionalLogWald:{table2,rounding,z975:cutoff,SE_lower_bound:d(SEmin),absZ_upper_bound:d(absZmax),
   twoSidedP_lower_bound:d(Pmin),twoSidedP_usingPrintedValues:d(PfromPrinted)}
},null,2));
