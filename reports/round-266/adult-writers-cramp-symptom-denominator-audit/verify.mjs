// Integer checks of printed aggregate shares; run node verify.mjs.
const nearest=(k,n,p,d)=>{const s=200*k*10**d;return ((2*p-1)*n<=s && s<(2*p+1)*n);};
const floor=(k,n,p,d)=>p*n<=100*k*10**d && 100*k*10**d<(p+1)*n;
function show(k,n,p,d){return {n,percent:100*k/n,nearest:nearest(k,n,p,d),truncate:floor(k,n,p,d)};}
const FHD=161,WC=158;
const fields=[["tremor",36,224],["pain",30,186],["mirror_dystonia",80,496],["sensory_trick",17,105]];
const rows=fields.map(([field,k,p])=>{
 const candidatesNearest=[],candidatesTruncate=[];
 for(let n=k;n<=FHD;n++){if(nearest(k,n,p,1))candidatesNearest.push(n);if(floor(k,n,p,1))candidatesTruncate.push(n);}
 return {field,k,printed:p/10,targetGroups:[show(k,WC,p,1),show(k,FHD,p,1)],candidatesNearest,candidatesTruncate};
});
const commonAllowingEither=[];
for(let n=1;n<=FHD;n++)if(rows.every(x=>x.candidatesNearest.includes(n)||x.candidatesTruncate.includes(n)))commonAllowingEither.push(n);
const typing=[["extension",71,4493],["flexion",44,2784],["mixed",43,2721]];
const subrows=typing.map(([description,k,p])=>({description,k,printed:p/100,calculations:show(k,WC,p,2)}));
const cohort={focalHandDystonia:FHD,initialFocalHandDystonia:133,initialSegmentalWithHandDystonia:28,writersCramp:WC,otherTaskSpecific:3,simpleWritersCramp:119,alsoOtherTasks:39,printedPatternCounts:typing.map(x=>x[1])};
console.log(JSON.stringify({cohort,printedSymptomIndicators:rows,commonAllowingEither,capsArePublicationGroups:true,patternPrinting:subrows},null,2));
