import { readFileSync } from 'node:fs';

function check(d) {
  const {csco2016,first1999,followup2007}=d.sourceRoles;
  const c=csco2016.observed, a=first1999.observed, b=followup2007.observed;
  const sum=xs=>xs.reduce((n,x)=>n+x,0);
  const rand=sum(a.randomizedObsTrt), elig=sum(a.eligibleObsTrt);
  const head=sum(a.pancreaticHeadObsTrt), peri=sum(a.periampullaryObsTrt);
  const out={originalRandomized:rand,originalEligible:elig,pancreaticHead:head,periampullary:peri,
    eligibleClosed:head+peri===elig && a.pancreaticHeadObsTrt.every((n,i)=>n+a.periampullaryObsTrt[i]===a.eligibleObsTrt[i]),
    omittedFromEligible:rand-elig,consensusDistanceFromRandomized:rand-c.randomized,
    consensusDistanceFromEligible:c.randomized-elig,
    consensusMatchesCombined1999:JSON.stringify(c.eligibleMixedMedianObsTrtMonths)===JSON.stringify(a.combinedMedianObsTrtMonths) && c.p===a.combinedLogRankP,
    consensusMatchesHead1999:JSON.stringify(c.eligibleMixedMedianObsTrtMonths)===JSON.stringify(a.pancreaticHeadMedianObsTrtMonths) && c.p===a.pancreaticHeadLogRankP,
    actualReferenceIs2007:csco2016.bibliography.identity.includes('2007'), followupSameRandomized:sum(b.randomizedObsTrt)===rand, publishedPByAnalysis:{combined1999:a.combinedLogRankP,head1999:a.pancreaticHeadLogRankP,followup2007:b.p}};
  if(rand!==218 || elig!==207 || !out.eligibleClosed || !out.consensusMatchesCombined1999 || out.consensusMatchesHead1999 || !out.actualReferenceIs2007 || !out.followupSameRandomized) throw new Error('published evidence mismatch');
  return out;
}

const d=JSON.parse(readFileSync(new URL('evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(check(d),null,2)+'\n');
