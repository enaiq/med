// R245: Pearson 2-by-3 and summary-statistic positive controls.
const groups=[37,42,31],n=groups.reduce((a,b)=>a+b,0),df=2;
const right=x=>Math.exp(-x/2);
function pearson(c){
 const a=c.reduce((s,k)=>s+k,0),p=a/n;
 const e=groups.map(k=>[k*p,k*(1-p)]);
 const actual=groups.map((k,i)=>[c[i],k-c[i]]);
 const x=actual.reduce((acc,row,i)=>acc+row.reduce((s,k,j)=>s+(k-e[i][j])**2/e[i][j],0),0);
 return {actual_2_by_3_transposed:actual,chi_square:x,p:right(x)};
}
const decimal=(a,b)=>Math.floor((2000*a+b)/(2*b))/10;
function compatible(a,q,max){
 return Array.from({length:max-a+1},(_,i)=>i+a).filter(k=>decimal(a,k)===q);
}
function row(c,pct,x,p){
 const q=pearson(c);
 return {printed_pct:pct,compatible_denominators:c.map((k,i)=>compatible(k,pct[i],groups[i])),
   printed_chi_square:x,printed_p:p,
   p_from_printed_chi_square:right(x),
   chi_rounding_p_interval:[right(x+.005),right(x-.005)],...q};
}
function anova(means,sd){
 const m=means.reduce((a,k,i)=>a+k*groups[i],0)/n;
 const b=means.reduce((a,k,i)=>a+groups[i]*(k-m)**2,0);
 const w=sd.reduce((a,k,i)=>a+(groups[i]-1)*k*k,0);
 const F=(b/2)/(w/(n-3));
 return {F,p:(1+2*F/(n-3))**(-(n-3)/2)};
}
const y={groups,total:n,df,chi_critical_for_point001:-2*Math.log(.001),
 work:row([33,28,10],[89.2,66.7,32.3],12.34,'.002'),
 depression:row([8,15,20],[21.6,35.7,64.5],10.08,'.006'),
 seizures:row([2,16,10],[5.4,38.1,32.3],12.13,'<.001'),
 positive:{female:pearson([30,28,17]),age:anova([38.1,42.8,44.3],[12.5,13.0,14.1]),education:anova([6.2,5.9,5.1],[2.2,2.4,1.6])}
};
if(df!==2||n!==110||y.seizures.chi_square.toFixed(2)!=='12.13'||y.seizures.p<.001||y.work.chi_square.toFixed(2)==='12.34'||y.depression.chi_square.toFixed(2)==='10.08'||y.positive.female.p.toFixed(3)!=='0.066'||y.positive.age.F.toFixed(2)!=='2.14'||y.positive.education.F.toFixed(2)!=='2.36'||[y.work,y.depression,y.seizures].some(x=>x.compatible_denominators.some((z,i)=>z.join()!==String(groups[i]))))throw Error('check');
console.log(JSON.stringify(y,null,2));
