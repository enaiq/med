// From Zhang et al., Table 4 (age), and Chen et al., Abstract and Table 3.
// Integer units: ten thousandths; closed bounds for three-place rounding.
const d=(a,b,printed) => ({point:(a-b)/1e4,envelope:[(a-b-10)/1e4,(a-b+10)/1e4],printedEnvelope:[(printed-5)/1e4,(printed+5)/1e4],boxesOverlap: a-b-10<=printed+5 && printed-5<=a-b+10});
const deltas={metricCFI:d(9830,9720,100),metricNFI:d(9780,9670,90),metricRMSEA:d(560,470,110),scalarMinusMetricRMSEA:d(970,560,220),scalarMinusConfiguralRMSEA:d(970,470,220)};
const sets=[
 {cells:[[53,63.77,30.09],[39,61.41,31.87],[37,73.38,23.66],[34,77.06,20.82]],published:2.866},
 {cells:[[33,72.73,24.43],[42,51.67,32.32],[28,65.89,24.84],[35,75.71,19.41]],published:6.554}
];
function anova(rows,p) {
  const m0=rows[0][1];
  const v=rows.map(([n,m,s])=>[n,m+p*Math.sign(m-m0),s-p]);
  const N=v.reduce((a,[n])=>a+n,0),k=v.length;
  const mean=v.reduce((a,[n,m])=>a+n*m,0)/N;
  const between=v.reduce((a,[n,m])=>a+n*(m-mean)**2,0);
  const within=v.reduce((a,[n,m,s])=>a+(n-1)*s**2,0);
  return (between/(k-1))/(within/(N-k));
}
const control=sets.map(({cells,published})=>{
  const x=[anova(cells,-0.0049),anova(cells,0.0049)];
  // Continuous path between these admissible inputs contains the printed result.
  if (!(Math.min(...x)<published && published<Math.max(...x))) throw Error("control");
  return {N:cells.reduce((a,[n])=>a+n,0),point:anova(cells,0),witnessValues:x,published};
});
if (deltas.metricCFI.envelope[0]!==0.010 || !deltas.metricCFI.boxesOverlap ||
    Object.values(deltas).slice(1).some(d=>d.boxesOverlap)) throw Error("delta");
console.log(JSON.stringify({deltas,control},null,2));
