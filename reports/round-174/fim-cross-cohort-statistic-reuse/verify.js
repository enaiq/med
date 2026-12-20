"use strict";
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
const eq=(a,b)=>a===b;
const pairEq=(a,b)=>a.every((x,i)=>eq(x,b[i]));
const countEq=(a,b)=>a.reduce((n,x,i)=>n+Number(eq(x,b[i])),0);
const flatten=(xs)=>xs.flat();
const round9=x=>+x.toFixed(9);
function grid(mean,n) {
 const cent=Number(mean.replace(".",""));
 const candidates=[];
 for(let k=n*18;k<=n*126;k++)if(2*Math.abs(100*k-cent*n)<=n)candidates.push(k);
 return {mean,n,total_interval:[n*(2*cent-1)/200,n*(2*cent+1)/200].map(round9),candidates};
}
function run(raw){
 const w=raw.epilepsy_Wang,l=raw.hypertension_Li,x=raw.bedridden_pressure_ulcers_Xu;
 const liSemanticT=[l.FIM_t_raw[0],l.FIM_t_raw[3],l.FIM_t_raw[2],l.FIM_t_raw[5]];
 assert.equal(l.FIM_t_raw[0],l.FIM_t_raw[1]);
 assert.equal(l.FIM_t_raw[3],l.FIM_t_raw[4]);
 const fPairs=w.FIM_mean_sd.filter((a,i)=>pairEq(a,l.FIM_mean_sd[i])).length;
 let off=0,offTrials=0;
 w.FIM_mean_sd.forEach((a,i)=>l.FIM_mean_sd.forEach((b,j)=>{if(i!==j){off+=Number(pairEq(a,b));offTrials++;}}));
 const f={mean_sd_pairs_equal:fPairs,mean_sd_scalar_matches:countEq(flatten(w.FIM_mean_sd),flatten(l.FIM_mean_sd)),t_matches:countEq(w.FIM_t,liSemanticT),off_position_matches:off,off_position_trials:offTrials};
 assert.deepEqual(f,{mean_sd_pairs_equal:6,mean_sd_scalar_matches:12,t_matches:4,off_position_matches:0,off_position_trials:30});
 const sad=(z)=>[...flatten(z.anxiety_depression_mean_sd),...z.anxiety_depression_t];
 const s1=sad(w),s2=sad(l),s3=sad(x);
 const three=s1.filter((v,i)=>v===s2[i]&&v===s3[i]).length;
 assert.equal(three,18);
 const qd=(z,n)=>z.quality_of_life_rows.flatMap(r=>[r.experimental[n],r.reference[n]]);
 const t=(z)=>z.quality_of_life_rows.map(r=>r.t);
 const qol={means_equal:countEq(qd(w,0),qd(l,0)),sd_equal:countEq(qd(w,1),qd(l,1)),t_equal:countEq(t(w),t(l))};
 assert.deepEqual(qol,{means_equal:12,sd_equal:0,t_equal:6});
 const rows=l.FIM_mean_sd.map((r,i)=>grid(r[0],l.FIM_printed_n_each_row[i]));
 const incompat=rows.filter(r=>r.candidates.length===0);
 assert.deepEqual(incompat.map(r=>r.mean),["76.91","46.79","85.34","95.26"]);
 return {FIM:f,SAS_SDS_same_in_all_three:three,QOL_controls:qol,scale_range:raw.scale_range,Li_FIM_integer_mean_windows:rows};
}
const a=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
process.stdout.write(JSON.stringify(run(a),null,2)+"\n");
