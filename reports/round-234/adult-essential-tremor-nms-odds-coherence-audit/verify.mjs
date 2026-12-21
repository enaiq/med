"use strict";
// Published aggregates only; no patient-level inputs or simulated cohort.
// Reproduce: node verify.mjs
const n=[514,558,584]; // Control, PD-TD, ET
const contrasts=[[2,0,"ET:control"],[1,0,"PD-TD:control"],[1,2,"PD-TD:ET"]];
const rows=[
  [
    "mood",
    [
      47,
      265,
      203
    ],
    [
      [
        5.24,
        3.75,
        7.48
      ],
      [
        8.99,
        6.38,
        12.66
      ],
      [
        1.7,
        1.34,
        2.15
      ]
    ]
  ],
  [
    "urinary",
    [
      169,
      339,
      192
    ],
    [
      [
        1,
        0.78,
        1.29
      ],
      [
        1.62,
        1.27,
        2.07
      ],
      [
        3.16,
        2.48,
        4.03
      ]
    ]
  ],
  [
    "fatigue",
    [
      62,
      274,
      181
    ],
    [
      [
        3.27,
        2.38,
        4.5
      ],
      [
        7.03,
        5.14,
        9.62
      ],
      [
        2.15,
        1.69,
        2.74
      ]
    ]
  ],
  [
    "insomnia",
    [
      117,
      246,
      245
    ],
    [
      [
        2.45,
        1.18,
        3.19
      ],
      [
        2.68,
        2.05,
        3.49
      ],
      [
        1.09,
        0.86,
        1.38
      ]
    ]
  ],
  [
    "constipation",
    [
      46,
      208,
      120
    ],
    [
      [
        2.63,
        1.83,
        3.78
      ],
      [
        6.05,
        4.27,
        8.56
      ],
      [
        2.3,
        1.77,
        2.99
      ]
    ]
  ],
  [
    "hyposmia",
    [
      30,
      223,
      54
    ],
    [
      [
        1.64,
        1.03,
        2.61
      ],
      [
        10.74,
        7.16,
        16.12
      ],
      [
        6.53,
        4.71,
        9.06
      ]
    ]
  ],
  [
    "hyperhidrosis",
    [
      27,
      125,
      96
    ],
    [
      [
        3.55,
        2.27,
        5.54
      ],
      [
        5.21,
        3.37,
        8.05
      ],
      [
        1.47,
        1.09,
        1.97
      ]
    ]
  ]
];
const z=1.959963984540054;
const q=(x,k=12)=>Number(x.toFixed(k));
const eq2=(x,y)=>x.toFixed(2)===y.toFixed(2);
const wald=(a,b,c,d)=>{
  const or=a*d/(b*c),se=Math.sqrt(1/a+1/b+1/c+1/d);
  return [or,Math.exp(Math.log(or)-z*se),Math.exp(Math.log(or)+z*se)];
};
const checked=rows.map(([key,yes,reported])=>{
  const estimates=contrasts.map(([i,j,comparison],k)=>{
    const t=[yes[i],n[i]-yes[i],yes[j],n[j]-yes[j]];
    const values=wald(...t);
    return {comparison,reported:reported[k],standardWald:values.map(x=>q(x)),matches:values.map((x,h)=>eq2(x,reported[k][h]))};
  });
  const [etCtrl,pdCtrl,pdEt]=reported.map(x=>Math.round(x[0]*100));
  // Each display to two places has interval [(2m-1)/200, (2m+1)/200).
  const lowProd=(2*etCtrl-1)*(2*pdEt-1),highProd=(2*etCtrl+1)*(2*pdEt+1);
  const lowPD=(2*pdCtrl-1)*200,highPD=(2*pdCtrl+1)*200;
  return {key,counts:yes,estimates,transitivity:{
    productWindow:[lowProd/40000,highProd/40000],directWindow:[lowPD/40000,highPD/40000],
    overlap:Math.max(lowPD,lowProd)<Math.min(highPD,highProd)
  }};
});
const all=checked.flatMap(x=>x.estimates);
const matchedPoints=all.filter(x=>x.matches[0]).length, matchedFields=all.flatMap(x=>x.matches).filter(Boolean).length;
const violated=checked.filter(x=>!x.transitivity.overlap).map(x=>x.key);
if(matchedPoints!==19||matchedFields!==54||violated.join()!=="mood,urinary")throw Error("printed comparisons");
const auc=[
  {key:"urinary",positivesWithMark:339,negativesWithoutMark:392,reported:.639},
  {key:"hyposmia",positivesWithMark:223,negativesWithoutMark:530,reported:.654},
].map(x=>({...x,calculated:q(.5*(x.positivesWithMark/n[1]+x.negativesWithoutMark/n[2]))}));
if(auc.some(x=>x.calculated.toFixed(3)!==x.reported.toFixed(3)))throw Error("binary AUC closure");
// Fixed-margin conditional equal-tail interval: noncentral hypergeometric weights.
// Closed margins; solve P(X>=observed)=.025 (lower), P(X<=observed)=.025 (upper).
const lf=[0];for(let i=1;i<=n[0]+n[1]+n[2];i++)lf[i]=lf[i-1]+Math.log(i);
const logchoose=(n,k)=>lf[n]-lf[k]-lf[n-k];
function exactCI(a,b,c,d){
  const r=a+b,s=c+d,y=a+c,low=Math.max(0,y-s),high=Math.min(r,y);
  const base=Array.from({length:high-low+1},(_,i)=>logchoose(r,i+low)+logchoose(s,y-i-low));
  function tail(logOR,right){
    const logs=base.map((v,i)=>v+(i+low)*logOR),mx=Math.max(...logs);
    let total=0,selected=0;
    logs.forEach((v,i)=>{const w=Math.exp(v-mx);total+=w;if(right?i+low>=a:i+low<=a)selected+=w;});
    return selected/total;
  }
  function root(right){
    let lo=-30,hi=30;
    for(let j=0;j<95;j++){
      const mid=(lo+hi)/2,v=tail(mid,right);
      if(right ? v<.025 : v>.025)lo=mid;else hi=mid;
    }
    return Math.exp((lo+hi)/2);
  }
  return [q(root(true)),q(root(false))];
}
const exactChecks={
  urinaryPdControl:exactCI(339,219,169,345),
  insomniaEtControl:exactCI(245,339,117,397),
  moodEtControl:exactCI(203,381,47,467)
};
console.log(JSON.stringify({sampleHeaders:n,matchedPoints,matchedFields,violated,checked,auc,exactChecks},null,2));
