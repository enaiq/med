// R278. Exact conditional probability ordering uses published group margins only.
const sum=a=>a.reduce((s,x)=>s+x,0);
const fac=[1n];
for(let i=1;i<=45;i++)fac[i]=fac[i-1]*BigInt(i);
const q=(x,d=12)=>Number(x.toFixed(d));
function exactTest(tab){
  const r=tab.map(sum),c=tab[0].map((_,j)=>sum(tab.map(row=>row[j]))),N=sum(r);
  // With fixed column margins, probability is proportional to the product of row multinomial coefficients.
  const weight=t=>t.reduce((acc,x)=>acc*(fac[sum(x)]/x.reduce((z,v)=>z*fac[v],1n)),1n);
  let totalWeight=0n,tailWeight=0n,nstate=0;
  const observedWeight=weight(tab);
  function enumerate(i,remaining,list){
    if(i===r.length-1){
      if(sum(remaining)!==r[i])throw Error("row margin mismatch");
      const w=weight([...list,remaining]);totalWeight+=w;if(w<=observedWeight)tailWeight+=w;nstate++;return;
    }
    const n=r[i];for(let a=0;a<=Math.min(n,remaining[0]);a++)for(let b=0;b<=Math.min(n-a,remaining[1]);b++){
      const d=n-a-b;if(d<=remaining[2])enumerate(i+1,[remaining[0]-a,remaining[1]-b,remaining[2]-d],[...list,[a,b,d]]);
    }
  }
  enumerate(0,c,[]);
  const norm=fac[N]/c.reduce((a,x)=>a*fac[x],1n);
  if(totalWeight!==norm)throw Error("conditional normalization mismatch");
  let pStat=0;for(let i=0;i<r.length;i++)for(let j=0;j<c.length;j++){const e=r[i]*c[j]/N;pStat+=(tab[i][j]-e)**2/e;}
  return {row_n:r,column_n:c,n:N,table:tab,pearson_chi_square:q(pStat),pearson_df:(r.length-1)*(c.length-1),fixed_margin_tables:nstate,
    fixed_margin_two_sided_p:q(Number(tailWeight)/Number(totalWeight)),tail_weight:String(tailWeight),total_weight:String(totalWeight)};
}
const inNd={brainstem:{printed_stat_label:"chi-square",printed_stat:16.136,printed_test:"Fisher",printed_p:"<0.001",...exactTest([[3,0,1],[0,7,0],[2,1,5]])},
  cerebellar:{printed_stat_label:"chi-square",printed_stat:17.601,printed_test:"Fisher",printed_p:"<0.001",...exactTest([[0,7,0],[9,0,1]])},
  population:{adult_floor:18,screened:229,included:214,groups:[36,115,63],surviving_n:sum([21,63,32]),deceased_n:sum([4,12,8]),lost_n:sum([11,40,23]),status_known_n:sum([21,63,32,4,12,8])}};
const display=(k,n)=>{
  const ticks=(2000n*BigInt(k)+BigInt(n))/(2n*BigInt(n));
  return (Number(ticks)/10).toFixed(1);
};
function partitions(limit){
  const a=[];
  for(let n=1;n<=limit;n++)for(let k=0;k<=n;k++)if(display(k,n)==="65.9"&&display(n-k,n)==="34.1")a.push([n,k,n-k]);
  return a;
}
const inWh={printed_total:39,printed_sex_counts:[25,14],printed_sex_percents:["65.9","34.1"],sex_percents_at_printed_n:[display(25,39),display(14,39)],cause_counts:[16,23],
  cause_percents_at_printed_n:[display(16,39),display(23,39)],compatible_partitions_up_to_39:partitions(39),minimum_hypothetical_partition:partitions(60)[0]};
if(inNd.brainstem.fixed_margin_two_sided_p>=.001||inNd.cerebellar.fixed_margin_two_sided_p>=.001||inNd.cerebellar.pearson_chi_square!==17||
  inWh.compatible_partitions_up_to_39.length!==0||inWh.minimum_hypothetical_partition[0]!==41)throw Error("aggregate comparison changed");
console.log(JSON.stringify({ningde:inNd,wuhan_literature:inWh},null,2));
