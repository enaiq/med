import {readFileSync} from 'node:fs';

function calculate(x) {
  const S=x.sources,T=S.translation,E=S.editorial,M=S.authorMain,H=S.hospital;
  const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
  const check=(x,s)=>{if(!x)throw Error(s)};
  check(T.fromDOI===x.study.editorialDOI&&E.refersToDOI===x.study.mainDOI,"citation identity");
  check(eq(T.asian.mediansMonths,E.asian.mediansMonths)&&T.asian.hazardRatio===E.asian.hazardRatio&&T.asian.p===E.asian.p&&T.asian.confidenceLevel===E.asian.confidenceLevel,"same Asian subgroup reported fields");
  const cents=x=>Math.round(100*x);
  const lower=cents(E.asian.ci[0])-cents(T.asian.ci[0]);
  check(T.asian.ci[1]===E.asian.ci[1]&&lower===30,"single printed CI boundary");
  check(eq(T.younger,E.younger),"other subgroup positive control");
  check(H.enrolled===M.randomized&&H.primaryEfficacy===M.primaryEfficacy,"reporting-level count control");
  return {packet:x.packet,citation:{chineseSourceNames: T.fromDOI,editorialNames:E.refersToDOI},asian:{common:{mediansMonths:T.asian.mediansMonths,hazardRatio:T.asian.hazardRatio,p:T.asian.p},chineseCI:T.asian.ci,editorialCI:E.asian.ci,lowerDifference:lower/100},youngerControl:T.younger,mainReport:{randomized:M.randomized,primaryEfficacy:M.primaryEfficacy,primaryOS:M.primaryOS},publicationNote:M.notice};
}

const evidence=JSON.parse(readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(calculate(evidence),null,2)+'\n');
