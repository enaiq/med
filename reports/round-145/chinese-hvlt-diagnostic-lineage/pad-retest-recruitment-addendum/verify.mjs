import {readFileSync} from 'node:fs';
const {n, rows, flow} = JSON.parse(readFileSync(new URL('inputs.json', import.meta.url)));
function tTail(t, df) {
  const f = x => Math.cos(x)**(df - 1);
  function integrate(a,b) {
    const n = 4000, h = (b-a)/n;
    let s = f(a)+f(b);
    for(let j=1;j<n;j++) s += (j%2 ? 4 : 2)*f(a+j*h);
    return s*h/3;
  }
  return integrate(Math.atan(t/Math.sqrt(df)),Math.PI/2)/integrate(0,Math.PI/2);
}
const results = rows.map(([name,m1,s1,m2,s2,,baseR]) => {
  const r = baseR-.005;
  const v = Math.max(...[-.005,.005].flatMap(dx => [-.005,.005].map(dy => {
    const x=s1+dx,y=s2+dy;
    return x*x+y*y-2*r*x*y;
  })));
  return {name,gain:+(m2-m1).toFixed(2),pUpper:tTail((m2-m1-.01)*Math.sqrt(n/v),n-1)};
});
if(results.some(x=>x.pUpper>=.0125)) throw Error('contrast');
const retained=flow.healthyRetained+flow.clinicRetained.reduce((a,b)=>a+b,0)+flow.formatsRetained;
if (retained!==flow.announced) throw Error('flow');
console.log(JSON.stringify({results,retained,healthyCompletedMinusAnnounced:flow.healthyCompleted-flow.announced},null,2));
