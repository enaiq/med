import { readFileSync } from "node:fs";

export function verify(d) {
  const norm=s=>s.trim().toLowerCase().replace(/\s+/g," ");
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const sum=x=>x.reduce((a,b)=>a+b,0);
  const one=x=>+x.toFixed(1);
  const {consensus:c,older:a,target:b,reportedConference:p,positiveControl:k}=d;
  const q=p.februaryASCOReport;
  const out={
    trialIdentity:{
      domesticExpandedTitleMatchesOriginalCAIRO:norm(c.printedTitlePrefix)===norm(a.publishedTitlePrefix),
      domesticExpandedTitleMatchesOriginalCAIRO3:norm(c.printedTitlePrefix)===norm(b.publishedTitlePrefix),
      domesticReferenceMatchesCAIRO3:c.referencedTrial===b.name&&c.referencedFirstAuthor==="Simkens",
      registries:[a.nct,b.nct],
      randomizedTotals:[sum(a.randomized),sum(b.randomized)],
      primaryEndpoints:[a.primaryEndpoint,b.primaryEndpoint]
    },
    medians:{
      order:b.groupOrder,
      cscoReportedPairOnAuthorPFS2:eq(p.displayedCSCOMedianPair,b.pfS2Months)&&p.displayedCSCOHR===b.pfS2HR,
      cscoReportedPairOnFebTT2PD:eq(p.displayedCSCOMedianPair,q.tt2pdMonths),
      februaryBothPairsMonths:{pfS2:q.pfS2Months,tt2pd:q.tt2pdMonths},
      februaryTT2PDMinusPFS2Months:q.tt2pdMonths.map((v,i)=>one(v-q.pfS2Months[i])),
      latePrimaryMatchesFebruaryPair:eq(b.pfS2Months,q.pfS2Months),
      pekingHospitalKeepsPFS1AndPFS2Separate:!eq(k.pfS1Months,k.pfS2Months)&&eq(k.pfS2Months,b.pfS2Months)
    },
    designAndObserved:{mayConferenceReinitiationPercent:p.mayConferenceReinitiationPercent,neitherObservedGroupPercentIs100:p.mayConferenceReinitiationPercent.every(v=>v<100)}
  };
  if(eq(a.nct,b.nct)||!out.trialIdentity.domesticExpandedTitleMatchesOriginalCAIRO||out.trialIdentity.domesticExpandedTitleMatchesOriginalCAIRO3||!out.trialIdentity.domesticReferenceMatchesCAIRO3||!eq(out.trialIdentity.randomizedTotals,[820,558])||!eq(out.trialIdentity.primaryEndpoints,["OS","PFS2"])||!out.medians.cscoReportedPairOnAuthorPFS2||out.medians.cscoReportedPairOnFebTT2PD||!out.medians.latePrimaryMatchesFebruaryPair||!out.medians.pekingHospitalKeepsPFS1AndPFS2Separate||!out.designAndObserved.neitherObservedGroupPercentIs100)throw Error("Printed comparison failed");
  return out;
}

if(process.argv[1]) {
  const source=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
  console.log(JSON.stringify(verify(source),null,2));
}
