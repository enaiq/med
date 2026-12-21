import { readFileSync } from "node:fs";

export function verify(d) {
  const {identity:m,original2019:a,table2024:b,chinese2025:c,reportedByHospital:h,author2021:t,main2022Scope:s}=d;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const keys=["iDFS","DDFS","OS"];
  const f=x=>[x.HR,x.CI,x.P];
  const uniqueTriplets=o=>new Set(keys.map(k=>JSON.stringify(f(o[k])))).size;
  const counts=keys.map(k=>{
    const x=c.listedEndpoints[k], y=h.listedEndpoints[k], z=t.listedEndpoints[k];
    return {
      label:k,
      threeYearRateDifferencePercentagePoints:+(x.rates[0]-x.rates[1]).toFixed(1),
      cnAndHospitalRatesSame:eq(x.rates,y.rates),
      cnAndHospitalSameHR:x.HR===y.HR,
      cnAndHospitalSameCI:eq(x.CI,y.CI),
      cnAndHospitalSameP:x.P===y.P,
      authorEarlyHR:z.HR
    };
  });
  const out={
    identity:{target:m.trial,nct:m.registry,adultReportedAgeRange:m.publishedAgeRange,randomized:m.randomized},
    trialLabels:{platinumInDomesticTable:b.containsPlatinum,platinumInAuthorPrimaryReport:a.randomizedArmsContainPlatinum,reference58IsPrimaryReport:b.referenceDoi===a.doi,reference58IsLaterSurvivalVersion:b.referenceDoi===s.doi,primaryEndpoint:a.primary,secondaryEndpoints:s.secondary,tablePCRMatchesPrimary:eq(b.listedPCR.rates,a.pCR.rates)&&b.listedPCR.P===a.pCR.continuityCorrectedP,tableSurvivalPairAndPMatchHospital_iDFS:eq(b.listedSurvival.rates,h.listedEndpoints.iDFS.rates)&&b.listedSurvival.P===h.listedEndpoints.iDFS.P},
    survivalTriplets:{endpointOrder:keys,cma2025DistinctTriplets:uniqueTriplets(c.listedEndpoints),hospital2022DistinctTriplets:uniqueTriplets(h.listedEndpoints),author2021DistinctTriplets:uniqueTriplets(t.listedEndpoints),perEndpoint:counts}
  };
  if(m.randomized!==b.displayedCount||m.publishedAgeRange[0]<18||!out.trialLabels.platinumInDomesticTable||out.trialLabels.platinumInAuthorPrimaryReport||!out.trialLabels.reference58IsPrimaryReport||out.trialLabels.reference58IsLaterSurvivalVersion||!out.trialLabels.tablePCRMatchesPrimary||!out.trialLabels.tableSurvivalPairAndPMatchHospital_iDFS||out.survivalTriplets.cma2025DistinctTriplets!==1||out.survivalTriplets.hospital2022DistinctTriplets!==3||out.survivalTriplets.author2021DistinctTriplets!==3||!counts.every(x=>x.cnAndHospitalRatesSame)||counts[1].cnAndHospitalSameHR||counts[2].cnAndHospitalSameHR||counts.some(x=>x.cnAndHospitalSameP))throw Error("unexpected crosswalk");
  return out;
}

if(process.argv[1]) {
  const s=JSON.parse(readFileSync(new URL("./source-values.json",import.meta.url),"utf8"));
  console.log(JSON.stringify(verify(s),null,2));
}
