import {readFileSync} from "node:fs";
const read=name=>readFileSync(new URL(name,import.meta.url),"utf8");
const compute=(q)=>{
 const sum=a=>a.reduce((a,b)=>a+b,0);
 const NN=(n,t)=>Array.from({length:n+1},(_,k)=>k).filter(k=>(2*t-1)*n<=2000*k&&2000*k<(2*t+1)*n);
 const rnd=(x,n=8)=>Number(x.toFixed(n));
 const A=q.ipass,C=q.china,R=q.liReview,Aobs=A.randomized.map((n,i)=>rnd(100*A.ittArmResponders[i]/n,1));
 return {
  mainland:{authorRandomizedTotal:sum(C.randomized),reviewProseMinusOriginal:R.chinaNProse-C.reportedOverallN,reviewTable2StatusSum:sum(R.chinaSubgroupCellsTable2),originalResponseCountOptionsByArm:C.randomized.map((n,i)=>NN(n,C.orrTenths[i])),reviewTable2ResponseCountOptionsByArm:C.randomized.map((n,i)=>NN(n,R.chinaOrrTable2Tenths[i])),activeArmTableVsAuthorPercentagePointDifference:(R.chinaOrrTable2Tenths[0]-C.orrTenths[0])/10,actualSubsetPercent:rnd(100*sum(C.randomized)/sum(A.randomized),1),medianPfsMonths:[...C.pfs.medians],pfsWithinChinaP:C.pfs.p,pfsTreatmentByCountryInteractionP:C.pfs.countryInteractionP,orrP:C.orrP},
  regional:{randomizedTotal:sum(A.randomized),reviewTable1StatusSum:sum(R.table1Statuses),reviewTable1StatusSurplus:sum(R.table1Statuses)-sum(A.randomized),formalStatusBuckets:[A.positiveStatuses,A.knownStatuses-A.positiveStatuses,sum(A.randomized)-A.knownStatuses],globalActiveArmRespondersMatchesReviewPositiveNumber:A.ittArmResponders[0]===R.table1Statuses[0],globalORRPercent:Aobs,primaryPfsNoninferiorityMargin:A.pfs.nonInferiorityMargin,primaryPfsCiUpperBelowMargin:A.pfs.ci[1]<A.pfs.nonInferiorityMargin,reportedOsIsSecondary:A.overallSurvival.primary===false,earlyOsCiContains1:A.overallSurvival.early.ci[0]<=1&&A.overallSurvival.early.ci[1]>=1,matureOsCiContains1:A.overallSurvival.mature.ci[0]<=1&&A.overallSurvival.mature.ci[1]>=1},
  domestic:{quitYearsDifference:A.quitYearsMin-q.jebm.quitYearsMin,disputedIntegerQuitYears:Array.from({length:A.quitYearsMin-q.jebm.quitYearsMin},(_,i)=>i+q.jebm.quitYearsMin),samePageDifferentDesignLabel:q.jebm.designSection!==q.jebm.discussionDesign}
 };
};
const got=JSON.stringify(compute(JSON.parse(read("./source-values.json"))),null,2)+"\n";
if(process.argv.includes("--check")&&got!==read("./results.json"))throw new Error("results.json mismatch");
process.stdout.write(got);
