// Formal published group aggregates and fixed inverse-variance replay only.
const rows=[
 ["Demir 2014",28,19.7,12.2,19,11.3,7.6],
 ["Im 2020",18,11.4,12.7,15,3.3,4.1],
 ["Helvaci Yilmaz 2016",30,15.97,10.43,30,6.57,6.56],
 ["Onur Yilmaz 2018",87,17.4,11.4,88,9,7.1],
 ["Aydin 2019",45,18.29,9.35,20,7.7,8.45],
 ["Gurkan 2022",80,17.48,11.89,50,6.98,7.69],
];
function fmt(x){return Number(x.toPrecision(12));}
function phiTailSquared(q,k){
  if(!Number.isInteger(k)||k<1||q<0)throw Error("positive integral dof and q>=0");
  const x=q/2;
  if(k%2===0){
    let term=Math.exp(-x), accum=term;
    for(let v=1;v<k/2;v++){term*=x/v;accum+=term;}
    return accum;
  }
  const start=Math.sqrt(x), steps=4096,h=12/steps, f=(a)=>Math.exp(-a*a);
  let integ=f(start)+f(start+12);
  for(let i=1;i<steps;i++)integ+=(i%2?4:2)*f(start+i*h);
  let sum=Math.min(1,2*integ*h/(3*Math.sqrt(Math.PI)));
  let term=2*Math.sqrt(x/Math.PI)*Math.exp(-x);
  for(let j=1;j<k;j+=2){sum+=term;term*=2*x/(j+2);}
  return Math.min(1,sum);
}
function pooled(p){
 const calc=p.map(([id,n,m,s,n0,m0,s0])=>({id,n,n0,d:m-m0,v:s*s/n+s0*s0/n0}));
 const totalWeight=calc.reduce((a,b)=>a+1/b.v,0);
 const md=calc.reduce((a,b)=>a+b.d/b.v,0)/totalWeight;
 const se=Math.sqrt(1/totalWeight),df=calc.length-1;
 const Q=calc.reduce((a,b)=>a+(b.d-md)**2/b.v,0);
 const individual=calc.map(t=>({
   label:t.id,mean_difference:fmt(t.d),variance:fmt(t.v),
   ci95:[fmt(t.d-1.96*Math.sqrt(t.v)),fmt(t.d+1.96*Math.sqrt(t.v))],
   share_of_total_weight_percent:fmt(100/(t.v*totalWeight))
 }));
 return {case_n:calc.reduce((a,b)=>a+b.n,0),control_n:calc.reduce((a,b)=>a+b.n0,0),md:fmt(md),se:fmt(se),
  ci95:[fmt(md-1.96*se),fmt(md+1.96*se)],z:fmt(md/se),Q:fmt(Q),Q_df:df,
  Q_right_p:df?fmt(phiTailSquared(Q,df)):null,
  I2_percent:df&&Q?fmt(100*Math.max(0,1-df/Q)):0,individual};
}
const comparable=pooled(rows);
const tableRows=rows.map((r,i)=> i===2?[r[0],r[1],r[2],10.46,r[4],57,r[6]]:r);
const tableAsIfAnalysis=pooled(tableRows);
const depression=pooled([
  ["Chen 2016",42,4.1,3.1,42,.7,1.3],
  ["Kocakaya 2023",52,7.82,4.23,57,4.78,3.44],
]);
const anxiety=pooled([
  ["Chen 2016",42,6.6,3.5,42,1.4,1.7],
  ["Kocakaya 2023",52,10.07,4.29,57,6.28,3.98],
]);
const counts=[
 ["PUMC all four among symptomatic adult clinic sample",162,4739],
 ["PUMC primary among symptomatic adult clinic sample",42,4739],
 ["PUMC secondary among symptomatic adult clinic sample",63,4739],
 ["PUMC mimics among symptomatic adult clinic sample",33,4739],
 ["PUMC unresolved among symptomatic adult clinic sample",24,4739],
 ["PUMC primary among those satisfying four criteria",42,162],
 ["PUMC poor sleep among primary",41,42],
 ["Li community's original denominator, reported age 16+",152,2101],
 ["REST primary care at least weekly symptoms",2223,23052],
].map(([role,n,d])=>({role,n,d,percentage:fmt(100*n/d)}));
const same=(a,b,d)=>a.toFixed(d)===b.toFixed(d);
if(42+63+33+24!==162||comparable.case_n!==288||comparable.control_n!==222||
   !same(comparable.md,9.30,2)||!same(comparable.ci95[0],7.65,2)||!same(comparable.ci95[1],10.94,2)||
   !same(comparable.Q_right_p,.92,2)||!same(comparable.individual[2].mean_difference,9.40,2)||
   !same(comparable.individual[2].share_of_total_weight_percent,13.9,1)||
   !same(depression.md,3.28,2)||!same(anxiety.md,4.69,2))
 throw Error("Published aggregate controls");
console.log(JSON.stringify({counts,screen_positive_partition:[42,63,33,24],BAI:{figure3_public_print_text:comparable,
  counterfactual_using_Table1_for_Yilmaz:tableAsIfAnalysis},
  HADS_positive_controls:{depression,anxiety}},null,2));
