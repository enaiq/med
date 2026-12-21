import {readFileSync} from 'node:fs';

function verify(e) {
  const P=e.sources.primary,W=e.sources.wang,L=e.sources.li;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const check=(truth,description)=>{if(!truth)throw Error(description)};
  const total=P.groupCounts.reduce((a,b)=>a+b,0);
  check(total===P.enrolled&&total===W.reportedCounts&&P.minimumAge===18,"trial sample number and printed adult criterion");
  check(W.firstPrimaryWording==="OS"&&W.laterPrimaryWording===P.primaryEndpoint&&W.firstPrimaryWording!==P.primaryEndpoint,"endpoint labels");
  check(eq(W.pfsMonthsInControlThenExperimentalOrder.slice().reverse(),P.pfsMonths),"same PFS values by arm");
  check(eq(L.groupRolesInPrecedingSentence,P.groupRoleLabels)&&L.resultSentenceLabels[0]===L.resultSentenceLabels[1]&&P.groupRoleLabels[0]!==P.groupRoleLabels[1],"comparison scope and repeated typeset arm label");
  check(eq(L.pfsMonths,P.pfsMonths)&&L.hrPfs===P.hrPfs&&eq(L.ciPfs,P.ciPfs)&&L.pPfs===P.pPfs,"result roles checked against formal abstract");
  check(W.citationOriginalDOI===e.trial.doi&&L.citationOriginalDOI===e.trial.doi,"references resolved");
  return {packet:e.packet,trial:e.trial,participantCount:total,adultCriterion:P.minimumAge,arms:P.groupCounts,endpoint:{firstChinese:W.firstPrimaryWording,laterChinese:W.laterPrimaryWording,trial:P.primaryEndpoint},printedDuplicateLabels:L.resultSentenceLabels,formalArmLabels:P.groupRoleLabels,pfsMonths:P.pfsMonths,pfsHR:P.hrPfs,pfsCI:P.ciPfs,pfsP:P.pPfs,domesticReferenceNumbers:[W.citation,L.citation]};
}

const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(evidence),null,2)+'\n');
