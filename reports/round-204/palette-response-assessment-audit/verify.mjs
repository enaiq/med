const n=369, arm=246, draws=14;
const C=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v*= (n-k+i)/i;return v};
const p=x=>C(arm,x)*C(n-arm,draws-x)/C(n,draws), observed=p(draws);
const two=Array.from({length:draws+1},(_,x)=>p(x)).filter(v=>v<=observed*(1+1e-12)).reduce((a,v)=>a+v,0);
console.log(JSON.stringify({observed:[14,0],groupSizes:[246,123],twoSided:two,oneSided:observed},null,2));
