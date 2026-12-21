"use strict";
const fs=require("node:fs"),path=require("node:path");
const x=JSON.parse(fs.readFileSync(path.join(__dirname,"inputs.json"),"utf8"));
function lg(z){const c=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7];if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-lg(1-z);z--;let x=.99999999999980993;for(let i=0;i<c.length;i++)x+=c[i]/(z+i+1);const t=z+7.5;return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(x);}
function cf(a,b,x){const min=1e-300,mx=350;const f=(v)=>Math.abs(v)<min?min:v;let qab=a+b,qap=a+1,qam=a-1,c=1,d=1/f(1-qab*x/qap),h=d;for(let m=1;m<=mx;m++){let m2=2*m,k=m*(b-m)*x/((qam+m2)*(a+m2));d=1/f(1+k*d);c=f(1+k/c);h*=d*c;k=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1/f(1+k*d);c=f(1+k/c);const dl=d*c;h*=dl;if(Math.abs(dl-1)<2.5e-14)return h;}throw Error("beta CF");}
function ib(x,a,b){if(x<=0)return 0;if(x>=1)return 1;const z=Math.exp(lg(a+b)-lg(a)-lg(b)+a*Math.log(x)+b*Math.log1p(-x));return x<(a+1)/(a+b+2)?z*cf(a,b,x)/a:1-z*cf(b,a,1-x)/b;}
function F(x,a,b){return ib(b/(b+a*x),b/2,a/2);}
function profile(n,s,q,maxScore){
 const base=q+1;let z=new Set([0]);
 for(let j=0;j<n;j++){const w=new Set();for(const i of z){const k=Math.floor(i/base),r=i%base;for(let v=0;v<=maxScore&&k+v<=s&&r+v*v<=q;v++)w.add((k+v)*base+r+v*v);}z=w;}
 return z.has(s*base+q);
}
function printedGrid(row,maxScore){
 const n=row.n,v=row.mean_Hundredths,d=row.sd_Hundredths,N=BigInt(n),H=N*(N-1n);const ans=[];
 for(let s=0;s<=n*maxScore;s++){
  if((2*v-1)*n>200*s||200*s>(2*v+1)*n)continue;
  for(let q=s;q<=n*maxScore*maxScore;q+=2){
   const z=40000n*(N*BigInt(q)-BigInt(s*s)),l=BigInt(2*d-1)**2n*H,u=BigInt(2*d+1)**2n*H;
   if(l<=z&&z<=u)ans.push({S:s,Q:q,aggregate_feasible:profile(n,s,q,maxScore)});
  }
 }
 return ans;
}
const stages=x.peng2007.published_order_three_state_summaries;
const grids=stages.map(q=>printedGrid(q,x.peng2007.scale_total_integer_bounds[1]));
if(grids.some(g=>g.length!==1||!g[0].aggregate_feasible))throw Error("integer-grid condition");
const sum=a=>a.reduce((p,q)=>p+q,0);
const N=sum(stages.map(a=>a.n)),S=sum(grids.flat().map(a=>a.S)),Q=sum(grids.flat().map(a=>a.Q));
const parts=sum(stages.map((g,i)=>grids[i][0].S**2/g.n));
const SSb=parts-S*S/N,SSw=Q-parts,df=[stages.length-1,N-stages.length],chinF=(SSb/df[0])/(SSw/df[1]),chinP=F(chinF,...df);
const fn=val=>{const t=Number(val),a=x.original.df;return{f:t,df:a,p:F(t,...a),full_rounding_p:[F(t+.005,...a),F(t-.005,...a)]};};
const out={
 english_witness:{n:x.original.n_residents,p_printed:x.original.printed_p_relation,...fn(x.original.F)},
 chinese_review_if_same_degrees_of_freedom:{n:x.liu2008.english_n,p_printed:x.liu2008.quoted_original.p_relation,...fn(x.liu2008.quoted_original.F)},
 published_gap_first_factor_english_source_and_chinese_citation_pp:Number((x.peng2007.quoted_original.first_factor_pct-x.original.combined_source_first_factor_pct).toFixed(8)),
 chinese_original_ordinary_assessment_model_fixed_integer_grid:{n_assessments:N,people:x.peng2007.n_residents,S,Q,states_aggregate_moment_candidates:grids,n_model_units:N,df,ss_between:SSb,ss_within:SSw,printed_F:x.peng2007.printed_F,F:chinF,P:chinP}
};
if(N!==x.peng2007.n_assessments||Number(chinF.toFixed(2))!==x.peng2007.printed_F||chinP>=.001||out.english_witness.full_rounding_p[0]<=.001)throw Error("source labels or comparison changed");
console.log(JSON.stringify(out,null,2));
