import fs from "node:fs";
import assert from "node:assert/strict";

function sumBinomialTail(lo,hi,n,p){
 const lg=[0];
 for(let i=1;i<=n;i++) lg.push(lg[i-1]+Math.log(i));
 let out=0;
 for(let k=lo;k<=hi;k++) out+=Math.exp(lg[n]-lg[k]-lg[n-k]+k*Math.log(p)+(n-k)*Math.log1p(-p));
 return out;
}
function invTail(f, rise){
 let lo=0,hi=1;
 for(let i=0;i<65;i++){
  const m=(hi+lo)/2;
  if((f(m)<0.025)===rise)lo=m;else hi=m;
 }
 return (lo+hi)/2;
}
function run(v){
 const t=v.study, rd=(n)=>Number(n.toFixed(6));
 const rows=v.counts.map(r=>{
  const a=invTail(p=>sumBinomialTail(r.x,r.n,r.n,p),true);
  const b=invTail(p=>sumBinomialTail(0,r.x,r.n,p),false);
  const c=[Math.round(100*a),Math.round(100*b)], rp=Math.round(100*r.x/r.n);
  return {population:r.population,arm:r.arm,count:[r.x,r.n],percentage:rd(100*r.x/r.n),
   rounded_pct:rp, exact95_percentage:[rd(100*a),rd(100*b)], rounded95_percentage:c,
   both_point_fields_match:rp===r.originalPct&&rp===r.domesticPct,
   original_95_two_limits_match:c[0]===r.originalCI[0]&&c[1]===r.originalCI[1]};
 });
 if(rows.some(r=>!r.both_point_fields_match||!r.original_95_two_limits_match)||t.randomized[0]+t.randomized[1]!==1301||
    v.reviewed.webBibliographyTitlePhase===t.phase||v.reviewed.printedTrialPhase!==t.phase||
    v.reviewed.printedEndpoint===t.sourceEndpoint||t.sapResponseCategories.join("+")!=="CR+PR")
  throw new Error("Evidence crosswalk mismatch");
 return {trial: t.id, roles:{source:t.sourceEndpoint, domestic:v.reviewed.printedEndpoint,
   domestic_body_phase:v.reviewed.printedTrialPhase, domestic_reference_title_phase:v.reviewed.webBibliographyTitlePhase, original_phase:t.phase},
  n:{randomized_total:t.randomized[0]+t.randomized[1],positive:t.pdL1PositiveN,
   response_evaluable_itt:v.counts[0].n+v.counts[1].n,
   response_evaluable_positive:v.counts[2].n+v.counts[3].n},
  response_audit:rows,
  exact_match_totals:{points:rows.filter(x=>x.both_point_fields_match).length,
   pairs_of_CI:rows.filter(x=>x.original_95_two_limits_match).length},
  PFS_threshold_context:{threshold:t.pfs.threshold,p_nominal_ITT:t.pfs.populations.ITT.sourceP,p_nominal_positive:t.pfs.populations.positive.sourceP,
   meets_threshold_ITT:t.pfs.populations.ITT.sourceP<=t.pfs.threshold,meets_threshold_positive:t.pfs.populations.positive.sourceP<=t.pfs.threshold},
  early_OS_two_year_positive_control:t.earlyOs2y,
 };
}

const v=JSON.parse(fs.readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const s=JSON.stringify(run(v),null,2)+"\n";
if(process.argv.includes("--check"))assert.equal(s,fs.readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(s);
