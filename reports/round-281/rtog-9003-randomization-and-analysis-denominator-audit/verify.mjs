import {readFileSync} from 'node:fs';

function calculate(x) {
  const s=x.sources,F=s.final,O=s.first,R=s.registry;
  const sum=Object.values(F.exclusionCounts).reduce((a,b)=>a+b,0);
  const assert=(t,m)=>{if(!t)throw Error(m)};
  assert(F.abstractWordRole==="were randomized"&&F.abstractArms===4,"printed abstract role");
  assert(F.bodyExcluded===sum,"published exclusion sum");
  assert(F.bodyAccrued-sum===F.bodyAnalyzed&&F.abstractCount===F.bodyAnalyzed,"same value bridges abstract and analyzed set");
  assert(F.bodyAccrued===R.actualEnrolled&&F.bodyAccrued===O.entered&&R.minimumEligibleAgeYears===18,"accrual identities and adult study criterion");
  assert(s.chineseFirst.refTargetDOI===x.id.firstDOI&&s.chineseFinal.refTargetDOI===x.id.finalDOI,"confirmed version references");
  return {packet:x.packet,abstract:{attachedCount:F.abstractCount,attachedPhrase:F.abstractWordRole,armCount:F.abstractArms},finalBody:{accrued:F.bodyAccrued,excluded:sum,analyzed:F.bodyAnalyzed},registry:{actualEnrolled:R.actualEnrolled,minimumAgeYears:R.minimumEligibleAgeYears},firstReport:{entered:O.entered,analyzable:O.analyzableForOutcome},versionAnalysisCountDifference:F.bodyAnalyzed-O.analyzableForOutcome,domesticReferenceRoles:{first:s.chineseFirst.refNumber,final:s.chineseFinal.refNumber}};
}

const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(calculate(evidence),null,2)+'\n');
