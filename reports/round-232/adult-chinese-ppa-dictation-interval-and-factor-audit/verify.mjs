// Tee et al., Neurology 2022. Public adult group margins and printed statistics only.
const data={groupN:[10,9,21,20],women:[3,6,6,13],men:[7,3,15,7],
 printedSexP:.045,threshold:36,maxScore:60,
 diagnostic:{sensitivity:{k:36,n:40,printed:[.807,.993]},specificity:{k:19,n:20,printed:[.854,1.046]}},
 pca:{eig:[1.902,1.390,1.107],printedPct:[31.70,23.16,18.45],printedTotalPct:73.31}};
const z95=1.959963984540054;
function wald(k,n){
  const p=k/n,d=z95*Math.sqrt(p*(1-p)/n);
  return [p-d,p+d];
}
function wilson(k,n){
  const p=k/n,c=z95*z95,g=1+c/n,m=(p+c/(2*n))/g,h=z95*Math.sqrt(p*(1-p)/n+c/(4*n*n))/g;
  return [m-h,m+h];
}
function tail(n,k,p,upper){
  let c=1,s=0;
  for(let i=0;i<=n;i++){
    if(upper?i>=k:i<=k)s+=c*p**i*(1-p)**(n-i);
    c=c*(n-i)/(i+1);
  }
  return s;
}
function exact(k,n){
  const root=(fun,increasing)=>{
    let lo=0,hi=1;
    for(let i=0;i<50;i++){
      const m=(lo+hi)/2;
      if((fun(m)<.025)===increasing)lo=m;else hi=m;
    }
    return (lo+hi)/2;
  };
  return [root(p=>tail(n,k,p,true),true),root(p=>tail(n,k,p,false),false)];
}
const sum=items=>items.reduce((a,b)=>a+b,0);
function integral(fn,a,b){
  let steps=24576,h=(b-a)/steps,s=fn(a)+fn(b);
  for(let i=1;i<steps;i++)s+=(i%2?4:2)*fn(a+i*h);
  return s*h/3;
}
function chiTail(chi,df){
  if(df===2)return Math.exp(-chi/2);
  const z=Math.sqrt(chi);
  const df1=1-2*integral(x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI),0,z);
  if(df===1)return df1;
  if(df===3)return df1+z*Math.sqrt(2/Math.PI)*Math.exp(-chi/2);
  throw Error("unexpected degrees of freedom");
}
function sex(groups){
  const p=sum(groups.map(i=>data.women[i]))/sum(groups.map(i=>data.groupN[i]));
  const chi=sum(groups.map(i=>{
    const n=data.groupN[i],ew=n*p,em=n*(1-p);
    return (data.women[i]-ew)**2/ew+(data.men[i]-em)**2/em; 
  }));
  const df=groups.length-1;
  return {chiSquare:chi,df,p:chiTail(chi,df)};
}
function choose(n,k){
  let r=1n;if(k<0||k>n)return 0n;
  for(let j=1;j<=Math.min(k,n-k);j++)r=r*BigInt(n-j+1)/BigInt(j);
  return r;
}
function exactSex(groups){
  const fs=groups.map(i=>data.women[i]),ns=groups.map(i=>data.groupN[i]),K=sum(fs);
  const w=fs.reduce((p,k,i)=>p*choose(ns[i],k),1n);
  let total=0n,tail=0n,numberOfMargins=0;
  function rec(i,k,weight){
    if(i===ns.length){
      if(k===0){total+=weight;numberOfMargins++;if(weight<=w)tail+=weight;}
      return;
    }
    for(let j=0;j<=Math.min(k,ns[i]);j++)rec(i+1,k-j,weight*choose(ns[i],j));
  }
  rec(0,K,1n);
  if(total!==choose(sum(ns),K))throw Error("exact margin weights");
  return {numberOfMargins,p:Number(tail)/Number(total)};
}
const pairwise=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairwise.push({groups:[i,j],p:sex([i,j]).p});
const minimumRaw=Math.min(...pairwise.map(c=>c.p));
const sex4=sex([0,1,2,3]),sex3=sex([0,1,2]);
const pca={};
for(const k of [6,8]){
  const pct=data.pca.eig.map(x=>100*x/k);
  pca[k]={shares:pct,total:sum(pct)};
}
const roundedSharesCompatible=(k)=>data.pca.eig.every((e,i)=>{
  const q=data.pca.printedPct[i]/100,qp=.005/100;
  return Math.max(e-.0005,(q-qp)*k)<Math.min(e+.0005,(q+qp)*k);
});
const ciResults=Object.fromEntries(Object.entries(data.diagnostic).map(([x,{k,n,printed}])=>[x,{
  printed,fraction:[k,n],point:k/n,wald:wald(k,n),wilson:wilson(k,n),clopperPearson:exact(k,n)}]));
const out={diagnostic:ciResults,
 sex:{printedTableP:data.printedSexP,allFour:sex4,threePPAOnly:sex3,
      exactFixedMargins:{four:exactSex([0,1,2,3]),threePPA:exactSex([0,1,2])}, pairwisePearson:pairwise,minimumPairwiseRawP:minimumRaw,minIfBonferroniAllSix:minimumRaw*6},
 pca:{published:data.pca,assumeStandardized:{"6":pca[6],"8":pca[8]},
       individualPrintedSharesCompatible:{six:roundedSharesCompatible(6),eight:roundedSharesCompatible(8)}}};
if(Object.values(ciResults).some(c=>c.wald.some((d,i)=>d.toFixed(3)!==c.printed[i].toFixed(3)))
 || sex4.p.toFixed(3)!=="0.045" || !(sex3.p>.05&&minimumRaw*6>.05)
 || !roundedSharesCompatible(6)||roundedSharesCompatible(8))throw Error("reproduction failed");
console.log(JSON.stringify(out,null,2));
