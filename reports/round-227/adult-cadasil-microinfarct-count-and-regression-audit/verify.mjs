// Offline reproduction: node verify.mjs
const rnd=(n,d=10)=>Number(n.toFixed(d));
const nTotal=60, lesionCount=16, nPatients=12, lesionFree=48, oneLesionN=8, multipleLesionN=4;
const one=[5,7,2,46], comparator=[1,11,2,46];
const z95=1.959963984540054, or=(one[0]*one[3])/(one[1]*one[2]), se=Math.sqrt(one.map(v=>1/v).reduce((a,b)=>a+b,0));
const interval=[Math.exp(Math.log(or)-z95*se),Math.exp(Math.log(or)+z95*se)];
// Two-sided normal tail at sqrt(chi-square with one df) via quadrature.
function normalTail2(z){
 const f=(x)=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI), n=1024, h=z/n;
 let s=f(0)+f(z);
 for(let i=1;i<n;i++)s+=(i%2===0?2:4)*f(i*h);
 return 1-2*s*h/3;
}
function choose(n,k){if(k<0||k>n)return 0;let p=1;for(let j=1;j<=k;j++) p=p*(n-j+1)/j;return p;}
function tests([a,b,c,d]){
 const n=a+b+c+d, rr=a+b, cc=a+c, diff=Math.abs(a*d-b*c), qden=(a+b)*(c+d)*(a+c)*(b+d);
 const chi=n*diff**2/qden, yates=n*Math.max(0,diff-n/2)**2/qden;
 const mass=(k)=>choose(cc,k)*choose(n-cc,rr-k)/choose(n,rr);
 let fisher=0;for(let k=Math.max(0,rr-(n-cc));k<=Math.min(rr,cc);k++){const p=mass(k);if(p<=mass(a)+1e-14)fisher+=p;}
 return {pearsonChi:rnd(chi),pearsonP:rnd(normalTail2(Math.sqrt(chi))),yatesChi:rnd(yates),
   yatesP:rnd(normalTail2(Math.sqrt(yates))),fisherTwoSided:rnd(fisher)};
}
const mean1=55.08, mean0=51.60, sd1=11.82,sd0=11.81;
const mean=(nPatients*mean1+lesionFree*mean0)/nTotal;
const varAge=((nPatients-1)*sd1**2+(lesionFree-1)*sd0**2+nPatients*(mean1-mean)**2+lesionFree*(mean0-mean)**2)/(nTotal-1);
const result={
 countRoles:{nTotal,nPatients,lesionFree,lesionCount,oneLesionN,multipleLesionN,
   patientPercent:rnd(100*nPatients/nTotal),lesionsPer100Patients:rnd(100*lesionCount/nTotal),lesionsInMultipleLesionSubgroup:lesionCount-oneLesionN},
 agePooling:{means:[mean1,mean0],sds:[sd1,sd0],pooledMean:rnd(mean),pooledSD:rnd(Math.sqrt(varAge)),printedMean:52.30,printedSD:11.80},
 pfo:{cells:one,oddsRatio:rnd(or),seLogOR:rnd(se),logWald95CI:interval.map(v=>rnd(v)),
   printedTriple:[16.429,2.655,101.643],reproducedTriple:[or,...interval].map(v=>rnd(v,3)),table2CrudeTests:tests(one)},
 neighbouringClinicalControl:{variables:['atrial fibrillation','mRS greater than 1'],cells:comparator,printedP:.554,expected:tests(comparator)}
};
if (nPatients+lesionFree!==nTotal || oneLesionN+multipleLesionN!==nPatients ||
    JSON.stringify(result.pfo.printedTriple)!==JSON.stringify(result.pfo.reproducedTriple) ||
    rnd(result.neighbouringClinicalControl.expected.pearsonP,3)!==.554 || rnd(mean,2)!==52.30 || rnd(Math.sqrt(varAge),2)!==11.80) throw Error('aggregate check');
console.log(JSON.stringify(result,null,2));
