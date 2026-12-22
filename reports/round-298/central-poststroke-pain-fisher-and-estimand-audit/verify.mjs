const published = {
  "osama": {
    "adultMinAge": 18,
    "totalStrokeN": 65,
    "cpspN": 23,
    "noCpspN": 42,
    "thalamicGroupN": 11,
    "extraThalamicGroupN": 12,
    "table2": [
      {
        "label": "hemibody including face",
        "first": 2,
        "second": 6,
        "printedP": 0.048,
        "displayDecimals": 3
      },
      {
        "label": "hemibody outside face",
        "first": 7,
        "second": 3,
        "printedP": 0.039,
        "displayDecimals": 3
      },
      {
        "label": "lower limbs",
        "first": 2,
        "second": 1,
        "printedP": 0.59,
        "displayDecimals": 2
      },
      {
        "label": "upper limbs",
        "first": 0,
        "second": 2,
        "printedP": 0.48,
        "displayDecimals": 2
      }
    ]
  },
  "zhang": {
    "cpspCasesInPublishedAnalysis": 632,
    "leftAmongCpsp": 0.41,
    "interval": [
      0.37,
      0.45
    ]
  }
};
const {osama:o}=published;
function comb(n,k){
  if(k<0||k>n)return 0;
  k=Math.min(k,n-k);
  let y=1;
  for(let i=1;i<=k;i++)y=Math.round(y*(n+1-i)/i);
  return y;
}
const rnd=p=>Number(p.toFixed(10));
function fisher(a,n,b,m){
  const total=a+b, d=comb(n+m,total);
  const weight=x=>comb(n,x)*comb(m,total-x);
  const observed=weight(a);
  let p2=0,pLo=0,pHi=0;
  for(let x=Math.max(0,total-m);x<=Math.min(total,n);x++){
    const w=weight(x);
    if(w<=observed)p2+=w;
    if(x<=a)pLo+=w;
    if(x>=a)pHi+=w;
  }
  return {twoSided:rnd(p2/d),less:rnd(pLo/d),greater:rnd(pHi/d),minimumOneSided:rnd(Math.min(pLo,pHi)/d)};
}
const r={
  observedCpspPercent:rnd(100*o.cpspN/o.totalStrokeN),
  painSiteGroupTotals:[o.table2.reduce((s,x)=>s+x.first,0),o.table2.reduce((s,x)=>s+x.second,0)],
  fisher:o.table2.map(x=>({label:x.label,printedP:x.printedP,...fisher(x.first,o.thalamicGroupN,x.second,o.extraThalamicGroupN)}))
};
for(let i=0;i<r.fisher.length;i++){
  const v=r.fisher[i], d=o.table2[i].displayDecimals;
  if ((Number(v.twoSided.toFixed(d))===v.printedP)!==(i>=2))throw new Error("Fisher printed-neighbour cross-check failed");
}
console.log(JSON.stringify({published,recomputed:r},null,2));
