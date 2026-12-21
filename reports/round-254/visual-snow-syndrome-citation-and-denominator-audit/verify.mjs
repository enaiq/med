const R=(k,n)=>Number((100*k/n).toFixed(8));
const puledda={selfAssessedVS:1104,completeVSS:1061,VSWithoutSyndrome:43,separateVSSLikeComparator:70};
const schankin={initialSeries:22,onlineResponses:275,completeOnlineResponses:235,interviewFrame:142,confirmedVS:78,atLeastThreeAdditionalSymptoms:72};
const uk={adultSurveyFrame:1015,compatibleVisualSnow:38,metSyndromeCriteria:22};
const result={
  puledda:{published:puledda,mainGroupsSum:puledda.completeVSS+puledda.VSWithoutSyndrome,mainCompleteVSSPct:R(puledda.completeVSS,puledda.selfAssessedVS),taxonomyOnlyComparisonCombined:puledda.completeVSS+puledda.separateVSSLikeComparator},
  schankin:{published:schankin,confirmedVSInInterviewPct:R(schankin.confirmedVS,schankin.interviewFrame),threeAdditionalAmongConfirmedVSPct:R(schankin.atLeastThreeAdditionalSymptoms,schankin.confirmedVS)},
  kondziella:{published:uk,VSPct:R(uk.compatibleVisualSnow,uk.adultSurveyFrame),VSSPct:R(uk.metSyndromeCriteria,uk.adultSurveyFrame)}
};
if(result.puledda.mainGroupsSum!==puledda.selfAssessedVS || result.kondziella.VSPct.toFixed(1)!=="3.7" || result.kondziella.VSSPct.toFixed(1)!=="2.2") throw Error("group identity");
console.log(JSON.stringify(result,null,2));
