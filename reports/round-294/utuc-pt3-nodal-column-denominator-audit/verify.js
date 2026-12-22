"use strict";

const pelvic={n:191,Nx:156,N0:35,printedNxPct:"81.7",printedN0Pct:"19.3"};
const ureter={n:111,Nx:95,N0:16,printedNxPct:"85.6",printedN0Pct:"14.4"};
const n=pelvic.n+ureter.n;
const pct=(k,d)=>(100*k/d).toFixed(6);
const p1=(k,d)=>(100*k/d).toFixed(1);
function compatible(k,d,targetTenthsPct) {
  return (2*targetTenthsPct-1)*d<=2000*k && 2000*k<(2*targetTenthsPct+1)*d;
}
const candidates=[];
for(let d=pelvic.N0;d<=pelvic.n;d++) if(compatible(pelvic.N0,d,193)) candidates.push(d);
const a=pelvic.N0,b=pelvic.Nx,c=ureter.N0,d=ureter.Nx;
const determinant=Math.abs(a*d-b*c);
const marginProduct=(a+b)*(c+d)*(a+c)*(b+d);
const chiYates=n*Math.max(0,determinant-n/2)**2/marginProduct;
function chiSquared1Survival(x) {
  const upper=Math.sqrt(x), parts=4096, dt=upper/parts;
  let value=1+Math.exp(-x/2);
  for(let i=1;i<parts;i++){ const t=i*dt; value+=(i%2?4:2)*Math.exp(-t*t/2); }
  return 1-Math.sqrt(2/Math.PI)*value*dt/3;
}
const pYates=chiSquared1Survival(chiYates);
const roundedChi=Number(chiYates.toFixed(2));
const pYatesIfIntermediateRounded=chiSquared1Survival(roundedChi);
const whole=g=>({...g,printedCellCountSum:g.Nx+g.N0,
  printedPercentSum:(Number(g.printedNxPct)+Number(g.printedN0Pct)).toFixed(1),
  nxPctUsingColumnN:p1(g.Nx,g.n),n0PctUsingColumnN:p1(g.N0,g.n),
  n0PrecisionPctUsingColumnN:pct(g.N0,g.n)});
if(n!==302||whole(pelvic).printedCellCountSum!==191||whole(ureter).printedCellCountSum!==111) throw Error("counts");
if(JSON.stringify(candidates)!=="[181]"||whole(pelvic).n0PctUsingColumnN!=="18.3") throw Error("denominator");
if(pYates.toFixed(3)!=="0.474"||pYatesIfIntermediateRounded.toFixed(3)!=="0.475") throw Error("precision");

console.log(JSON.stringify({
  fullCohortN:n,renalPelvic:whole(pelvic),ureteral:whole(ureter),
  conditionalRenalDenominatorCandidatesForPrinted19_3Percent:candidates,
  tableLevelComparison:{
    printedP:"0.475",yatesChiSquareDF1:chiYates.toFixed(9),yatesP:pYates.toFixed(9),
    yatesChiSquareIfRoundedFirst:roundedChi.toFixed(2),
    yatesPIfChiSquareRoundedFirst:pYatesIfIntermediateRounded.toFixed(9)
  }
},null,2));
