import fs from "node:fs";
import assert from "node:assert/strict";

function choose(n,k){
 if(k<0||k>n)return 0;
 let p=1;for(let i=1,m=Math.min(k,n-k);i<=m;i++)p*=((n-m+i)/i);
 return p;
}
function fisher(x,n,y,m){
 const total=x+y, w=(j)=>choose(n,j)*choose(m,total-j)/choose(n+m,total), w0=w(x);
 let p=0;for(let j=Math.max(0,total-m);j<=Math.min(n,total);j++)if(w(j)<=w0*(1+1e-11))p+=w(j);
 return Math.min(1,p);
}
function run(v){
 const A=v.TAX327,B=v.frontiers,C=v.China, sum=xs=>xs.reduce((x,y)=>x+y,0), r=(x,n=6)=>Number(x.toFixed(n));
 const rr=C.listedTumor.map(({n,counts})=>({evaluable:n,listed:sum(counts),balance:n-sum(counts),response:counts[0]+counts[1]}));
 const g=C.reportedResponse.map(({endpoint,counts,printed,p})=>{
  const [[x,n],[y,m]]=counts, q=fisher(x,n,y,m);
  const rp=[r(100*x/n,2),r(100*y/m,2)];
  return {endpoint,counts,rounded_percentage:rp,fisher_2s:r(q),printed_p:p,
    both_percentages_reproduced:rp[0]===printed[0]&&rp[1]===printed[1],p_4_decimals_reproduced:r(q,4)===p};
 });
 if(A.totalN!==sum(A.randN)||sum(B.printedControlLines.map(x=>x.n))+B.printedExperiment.n===A.totalN||
    B.reportedA_vs_controlHR===A.OS.A_vs_control.hr||rr.some((x,i)=>x.response!==C.reportedResponse[0].counts[i][0])||
    g.some(x=>!x.both_percentages_reproduced||!x.p_4_decimals_reproduced))throw Error("Evidence crosswalk mismatch");
 return {
  TAX327:{original_group_counts:A.randN,original_sum:sum(A.randN),printed_three_number_sum:sum(B.printedControlLines.map(x=>x.n))+B.printedExperiment.n,
   printed_total:B.reportedTotal,substantive_original_comparator_count:A.randN[2],
   crosswalk_same_initial_OS_pair:[A.OS.medians[0],A.OS.medians[2]],
   original_OS_HR_A_vs_control:A.OS.A_vs_control,source_table_printed_HR_A_vs_control:B.reportedA_vs_controlHR},
  China_trial:{randomized:C.totalRandomized,age_ranges:C.ageRanges,KPS_published_roles:{method_minimum:C.KPS.methodMinimum,baseline_ranges:C.KPS.baselineRanges,control_minimum_minus_inclusion_threshold:C.KPS.baselineRanges[1][0]-C.KPS.methodMinimum,statement:C.KPS.timeRelation},reported_tumor_categories:C.categories,displayed_category_sums:rr,response_reproduction:g}
 };
}

const v=JSON.parse(fs.readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
const s=JSON.stringify(run(v),null,2)+"\n";
if(process.argv.includes("--check"))assert.equal(s,fs.readFileSync(new URL("./results.json",import.meta.url),"utf8"));
process.stdout.write(s);
