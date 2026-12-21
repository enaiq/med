// Node 18+ : node verify.mjs
// Reproduces only arithmetic on published aggregate values, offline and with no dependencies.
function run() {
  const zcrit = 1.959963984540054;
  function p2(z) {
    const lo=Math.abs(z), hi=10, n=4096;
    if(lo>=hi)return 0;
    const f=x=>Math.exp(-x*x/2);
    let t=f(lo)+f(hi);
    for(let i=1;i<n;i++)t+=(i%2?4:2)*f(lo+(hi-lo)*i/n);
    return Math.sqrt(2/Math.PI)*t*(hi-lo)/n/3;
  }
  const round=(v,n=9)=>Number(v.toFixed(n));
  function calc({name,hr,L,U,bodyP,tableP}) {
    const d=.005;
    const se=Math.log(U/L)/(2*zcrit);
    const p=p2(Math.log(hr)/se);
    const zmin=Math.abs(Math.log(hr+d))*2*zcrit/Math.log((U+d)/(L-d));
    const zmax=Math.abs(Math.log(hr-d))*2*zcrit/Math.log((U-d)/(L+d));
    const min=p2(zmax), max=p2(zmin);
    const pFits=pv=>pv+.0005>=min && pv-.0005<=max;
    return {name,hr,CI95:[L,U],bodyP,tableP,bodyMinusTableP:round(bodyP-tableP,3),approximateSE:round(se),pFromDisplayedValues:round(p),outerWaldPWithTwoDecimalRounding:[round(min),round(max)],bodyPWindowIntersects:pFits(bodyP),tablePWindowIntersects:pFits(tableP)};
  }
  const rows=[
    calc({name:"node-negative DFS",hr:.68,L:.50,U:.92,bodyP:.006,tableP:.012}),
    calc({name:"node-positive DFS",hr:.87,L:.72,U:1.05,bodyP:.248,tableP:.152})
  ];
  const h1=[.705,.715],h2=[.725,.735];
  const positiveControls={
    samePrintedShortDurationDFS:{hr:.88,CI95:[.73,1.01],p:.073},
    trialActualArms:[448,428],trialActualTotal:448+428,
    trialOverallDFS:[.82,.63,1.06,.136],
    trialPhenotypeInteractionP:{DFS:.0694,OS:.0052}
  };
  const out={rows, longerDurationDFS:{body:[.71,.60,.84],tableAndAbstract:[.73,.62,.86],bodyHRRoundingWindow:h1,tableAndAbstractHRRoundingWindow:h2,minimumRoundedSeparation:round(h2[0]-h1[1],3)},positiveControls};
  const ok=rows.every(r=>!r.bodyPWindowIntersects&&r.tablePWindowIntersects) && out.longerDurationDFS.minimumRoundedSeparation===.01 && positiveControls.trialActualTotal===876;
  if(!ok)throw new Error("Published-field audit assertion failed");
  return out;
}
console.log(JSON.stringify(run(),null,2));
