// 使用已刊组级数字独立重算；node verify.mjs > results.json
const F=(x)=>Number(x.toFixed(9));
const z975=1.959963984540054;
function pNormal(z){
  const n=8192,end=12,h=(end-z)/n,f=t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI);
  let v=f(z)+f(end);
  for(let i=1;i<n;i++) v+=(i%2?4:2)*f(z+i*h);
  return 2*h*v/3;
}
const brazilInput=[
 {item:"Side",or:.09,ci:[.4,2],orHalf:.005,lowerHalf:.05},
 {item:"Dyslipidemia",or:.41,ci:[1.8,2.6],orHalf:.005,lowerHalf:.05},
 {item:"BPH",or:.41,ci:[1.7,2.1],orHalf:.005,lowerHalf:.05}
];
const brazil=brazilInput.map(x=>({...x,gap:F(x.ci[0]-x.or),minGapUnderDecimalRounding:F((x.ci[0]-x.lowerHalf)-(x.or+x.orHalf))}));
function condWald(or,l,u){
  return pNormal(Math.abs(Math.log(or))*2*z975/Math.log(u/l));
}
const mayoInput=[
 {item:"Hypertension",or:4.14,ci:[1.61,10.65],pPrint:"<0.001"},
 {item:"Diabetes",or:4.12,ci:[1.43,11.92],pPrint:"0.003"},
 {item:"Diabetic retinopathy",or:3.66,ci:[.34,38.90],pPrint:"0.283"},
 {item:"Coronary artery disease",or:1.07,ci:[.40,2.83],pPrint:"0.900"},
 {item:"Ischemic stroke",or:2.58,ci:[.64,10.42],pPrint:"0.185"}
];
const mayo=mayoInput.map(x=>{
  const [l,u]=x.ci,o=x.or,h=.005;
  return {...x,intervalGeometricCenter:F(Math.sqrt(l*u)),pLogWald:F(condWald(o,l,u)),pLogWaldDecimalBox:[F(condWald(o+h,l+h,u-h)),F(condWald(o-h,l-h,u+h))]};
});
const outcome=[53,27,6],s=a=>a.reduce((m,k)=>m+k,0),percent=(a,n)=>a.map(k=>F(100*k/n)),n=86;
const laterality=[83,3],etiology=[33,18,10,4,3,3,3,6,6];
const gannan={n,laterality,totalLaterality:s(laterality),etiology,totalEtiology:s(etiology),outcome,totalOutcome:s(outcome),outcomePercent:percent(outcome,n)};
if(brazil.some(x=>x.minGapUnderDecimalRounding<=0)||mayo[0].pLogWaldDecimalBox[0]<=.001||mayo[1].pLogWaldDecimalBox[0]<=.0035||[gannan.totalLaterality,gannan.totalEtiology,gannan.totalOutcome].some(x=>x!==86)) throw new Error("Group arithmetic check failed");
console.log(JSON.stringify({brazil,mayo,gannan},null,2));
