// node verify.mjs, no dependencies or network. Published group-level values only.
function run(){
 const subgroup=[1870,1077,1295];
 const i=[334,668];
 const rates={TC:88.2,TaxAC:90.7};
 const pooledArms=["TC","TaxAC"], citedComparison=["TAC","AC"];
 const print4x=100-41;
 const a={authorConferencePooledRecords:subgroup.reduce((a,b)=>a+b,0),
 separateParentCounts:subgroup,
 interimPlannedFraction:i[0]/i[1],
 idfsDifferencePercentagePoints:+(rates.TaxAC-rates.TC).toFixed(2),
 principalPooledArms:pooledArms,
 chineseSecondSentenceArms:citedComparison,
 ACIsPrincipalPooledArm:pooledArms.includes("AC"),
 printedNodeNegativePercent:41,
 conditionalTwoBucketComplementPercent:print4x,
 interviewWordDenotingScope:"均"};
 if(a.authorConferencePooledRecords!==4242||a.interimPlannedFraction!==.5||a.idfsDifferencePercentagePoints!==2.5||a.ACIsPrincipalPooledArm||a.conditionalTwoBucketComplementPercent!==59)throw new Error("Audit fixture failed");
 return a;
}
console.log(JSON.stringify(run(),null,2));
