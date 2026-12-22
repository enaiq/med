// node verify.mjs > results.json
// Fixed published aggregate margins, no participant data or prediction model.
const published={
  comparison:[450,450],
  split:{total:900,methodsRatio:[.7,.3],table4:[675,225],caseBySplit:[334,116],controlBySplit:[341,109]},
  rows:[
    {name:"education_level",a:[281,100,69],b:[306,93,51],printedStatistic:-1.912,printedP:.056},
    {name:"mental_status",a:[415,20,15],b:[425,9,16],printedStatistic:-1.280,printedP:.201}
  ],
  categoricalControl:{a:[311,139],b:[253,197],printedChiSquare:15.976}
};
const sum=a=>a.reduce((x,y)=>x+y,0);
const r=(v,k=8)=>+v.toFixed(k);
function erf(x){let s=0,t=x;for(let j=0;j<100;j++){s+=t/(2*j+1);t*=-x*x/(j+1);}return s*2/Math.sqrt(Math.PI);}
function ordinaryPearson(a,b){
  const n1=sum(a),n2=sum(b),n=n1+n2;
  return a.reduce((s,x,j)=>{const total=x+b[j],e1=n1*total/n,e2=n2*total/n;return s+(x-e1)**2/e1+(b[j]-e2)**2/e2;},0);
}
function ordinalRank(a,b){
  const n1=sum(a),n2=sum(b),n=n1+n2;
  let u=0,previous=0,ties=0;
  for(let j=0;j<a.length;j++){
    u+=a[j]*(previous+b[j]/2);
    previous+=b[j];
    const t=a[j]+b[j];
    ties+=t**3-t;
  }
  const v=n1*n2/12*(n+1-ties/(n*(n-1)));
  const z=-Math.abs(u-n1*n2/2)/Math.sqrt(v);
  return [z,1-erf(-z/Math.SQRT2)];
}
const s=published.split, q=published.categoricalControl;
const out={
  study_split:{methods_ratio:s.methodsRatio,implied_sizes_if_exact_quota:s.methodsRatio.map(x=>s.total*x),printed_table_sizes:s.table4,printed_implied_ratio:s.table4.map(x=>x/s.total),printed_case_counts:s.caseBySplit,printed_control_counts:s.controlBySplit,combined_case_count:sum(s.caseBySplit),combined_control_count:sum(s.controlBySplit)},
  two_ordinal_rows:published.rows.map(x=>{const [z,p]=ordinalRank(x.a,x.b);const chi=ordinaryPearson(x.a,x.b);return {...x,n:[sum(x.a),sum(x.b)],pearson_df:2,pearson_chi_square:r(chi),pearson_p:r(Math.exp(-chi/2)),rank_z_using_smaller_u:r(z),rank_two_sided_normal_p:r(p),rank_reproduces_display:r(z,3)===x.printedStatistic&&r(p,3)===x.printedP};}),
  adjacent_binary_control:{...q,pearson_chi_square:r(ordinaryPearson(q.a,q.b))}
};
if(sum(s.table4)!==s.total||sum(s.caseBySplit)!==450||sum(s.controlBySplit)!==450||s.caseBySplit.some((v,j)=>v+s.controlBySplit[j]!==s.table4[j])||out.two_ordinal_rows.some(y=>!y.rank_reproduces_display)||r(out.adjacent_binary_control.pearson_chi_square,3)!==q.printedChiSquare) throw Error("published group audit changed");
console.log(JSON.stringify(out,null,2));
