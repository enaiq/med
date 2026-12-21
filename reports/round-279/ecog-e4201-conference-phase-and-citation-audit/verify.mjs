import { readFileSync } from 'node:fs';

function check(e) {
  const {trialSite,c08,c09,final,wj,cs14,cs16}=e.sources;
  const a=c08.published,b=c09.published,f=final.published;
  const sum=b.eligibleArmCounts.reduce((i,j)=>i+j,0);
  const round2=Number(f.p.toFixed(2)), truncate2=Math.trunc(f.p*100)/100;
  const r={c08Phase:a.phaseInTitle,c09Phase:b.phaseInTitle,centerPhase:trialSite.published.phase,
    sameID:a.trial===b.trial && a.trial===trialSite.published.trial,
    c09ReferencesC08:b.explicitBackReference===a.abstract, domesticRef12CitesC08:wj.published.cites===a.abstract,
    enrollmentDatesMatch:a.interval.every((v,i)=>v===b.interval[i]), enrolledBoth:a.enrolled===b.enrolled?a.enrolled:null,
    c08EnrollmentMinusIneligible:a.enrolled-a.ineligible, c09Eligible:b.eligible, c09ArmsTotal:sum,
    finalP:f.p, printedChineseP2014:cs14.published.printedP, printedChineseP2016:cs16.published.printedP,
    finalPRounded2:round2, finalPTruncated2:truncate2};
  if(!r.sameID||!r.c09ReferencesC08||!r.domesticRef12CitesC08||!r.enrollmentDatesMatch||r.enrolledBoth!==74||r.c08EnrollmentMinusIneligible!==sum||sum!==b.eligible||a.phaseInTitle===b.phaseInTitle||round2===truncate2||f.p!==cs16.published.printedP) throw new Error('source fields');
  return r;
}

const src=JSON.parse(readFileSync(new URL('evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(check(src),null,2)+'\n');
