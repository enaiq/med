// Only formally printed, study-level clinical summaries are used. No subject-level data.
const z={
  n:61,
  bsdi:{baseline:2.50,follow:[1.36,.66,.49],printedChange:[1.19,1.89,2.06]},
  jrs:{baseline:5.97,follow:[2.67,1.62,2.13],printedChange:[3.31,4.36,3.85],
       baselinePM:.19,followPM:[.22,.17,.80],changePM:[.23,.21,.21],min:0,max:8},
  strata:{n:[46,15],baseline:[2.23,2.64],month1:[.62,.75],wholeMonth1:.66}
};
const js={n:[40,30],ageM:[47.23,49.33],ageSD:[9.20,8.29],printStats:[-.96,.512],
          sexCounts:[[22,18],[13,17]],printSex:[.93,.334]};
const u=.005;
const pw=(m,n)=>(m[0]*n[0]+m[1]*n[1])/(n[0]+n[1]);
const range=(a,w=u)=>[a-w,a+w];
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const minus=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const intersect=(a,b)=>Math.max(a[0],b[0])<Math.min(a[1],b[1]);
const dif=(cells)=>cells.follow.map((v,i)=>({
  marginalDifference:cells.baseline-v,
  compatibleDifferenceWithRounding:minus(range(cells.baseline),range(v)),
  publishedChange:cells.printedChange[i],
  compatiblePublishedChange:range(cells.printedChange[i]),
  impliedBaselineRange:plus(range(v),range(cells.printedChange[i])),
  overlap:intersect(minus(range(cells.baseline),range(v)),range(cells.printedChange[i]))
}));
const jrsSemMax=Math.sqrt((z.jrs.follow[2]+u-z.jrs.min)*(z.jrs.max-z.jrs.follow[2]-u)/(z.n-1));
const p3mLower=Math.max(0,z.jrs.followPM[2]-u-z.jrs.baselinePM-u);
const p3mUpper=z.jrs.changePM[2]+u;
function logGamma(x){
  const co=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,
  12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.505632735149312e-7];
  if(x<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*x))-logGamma(1-x);
  x-=1;
  let a=.99999999999980993;
  for(let i=0;i<co.length;i++)a+=co[i]/(x+i+1);
  let t=x+co.length-.5;
  return .5*Math.log(2*Math.PI)+(x+.5)*Math.log(t)-t+Math.log(a);
}
function integrate(fn,a,b){
  const n=32768,h=(b-a)/n;
  let v=fn(a)+fn(b);
  for(let i=1;i<n;i++)v+=(i%2?4:2)*fn(a+h*i);
  return v*h/3;
}
function pT(t,df) {
  const c=Math.exp(logGamma((df+1)/2)-logGamma(df/2))/Math.sqrt(df*Math.PI);
  return 1-2*integrate(x=>c*(1+x*x/df)**(-(df+1)/2),0,Math.abs(t));
}
function age(g1,g2,equalVar){
  const [n,m]=js.n,[a,s]=g1,[b,t]=g2;
  const ap=s*s/n,bp=t*t/m;
  const df=equalVar?n+m-2:(ap+bp)**2/(ap*ap/(n-1)+bp*bp/(m-1));
  const se=Math.sqrt(equalVar?((n-1)*s*s+(m-1)*t*t)/df*(1/n+1/m):ap+bp);
  const T=(a-b)/se;
  return {t:T,df,p:pT(T,df)};
}
function trange(equal){
  let a=[],b=[];
  for(const x of range(js.ageM[0]))for(const y of range(js.ageM[1]))
  for(const s of range(js.ageSD[0]))for(const t of range(js.ageSD[1])){
    const q=age([x,s],[y,t],equal);
    a.push(q.t);b.push(q.df);
  }
  const tu=[Math.min(...a),Math.max(...a)]; 
  // Outer safe P range: Student t two-sided probability at fixed positive |t| declines with df.
  return {t:tu,df:[Math.min(...b),Math.max(...b)],pConservative:[pT(tu[0],Math.max(...b)),pT(tu[1],Math.min(...b))]};
}
function sex([[a,b],[c,d]]){
  const N=a+b+c+d;const x=N*(a*d-b*c)**2/((a+b)*(c+d)*(a+c)*(b+d));
  return {chiSquare:x,p:1-2*integrate(t=>Math.exp(-t*t/2)/Math.sqrt(2*Math.PI),0,Math.sqrt(x))};
}
const out={
  zhejiang:{n:z.n,
    bsdiChangesByVisit:dif(z.bsdi),jrsChangesInternalControl:dif(z.jrs),
    pooledBSDIBaseline:{fromStratumCenters:pw(z.strata.baseline,z.strata.n),fromStrataRoundedRange:range(pw(z.strata.baseline,z.strata.n)),wholeRoundedRange:range(z.bsdi.baseline)},
    pooledBSDIMonth1Control:{fromStratumCenters:pw(z.strata.month1,z.strata.n),fromStrataRoundedRange:range(pw(z.strata.month1,z.strata.n)),wholeRoundedRange:range(z.strata.wholeMonth1)},
    month3JRS:{printedTerms:{baselinePM:z.jrs.baselinePM,followPM:z.jrs.followPM[2],changePM:z.jrs.changePM[2]},printedChangeDispersionUpper:p3mUpper,
      triangleLowerIfSamePairedSDOrMeanSE:p3mLower,bhatiaDavisMaxOrdinaryMeanSE:jrsSemMax,printedFollowPMInterval:range(z.jrs.followPM[2])}},
  jiangsu:{age:{printed:js.printStats,
      welch:age([js.ageM[0],js.ageSD[0]],[js.ageM[1],js.ageSD[1]],false),welchRounding:trange(false),
      pooled:age([js.ageM[0],js.ageSD[0]],[js.ageM[1],js.ageSD[1]],true),pooledRounding:trange(true)},
    sexPositiveControl:{printed:js.printSex,...sex(js.sexCounts)}}
};
if(out.zhejiang.bsdiChangesByVisit.some(a=>a.overlap)||out.zhejiang.jrsChangesInternalControl.some(a=>!a.overlap))throw Error("paired ranges");
if(intersect(out.zhejiang.pooledBSDIBaseline.fromStrataRoundedRange,out.zhejiang.pooledBSDIBaseline.wholeRoundedRange)
 || !intersect(out.zhejiang.pooledBSDIMonth1Control.fromStrataRoundedRange,out.zhejiang.pooledBSDIMonth1Control.wholeRoundedRange))throw Error("pooled rounding");
if(p3mLower<=p3mUpper||jrsSemMax>=.795||out.jiangsu.sexPositiveControl.p.toFixed(3)!=="0.334")throw Error("controls");
console.log(JSON.stringify(out,null,2));
