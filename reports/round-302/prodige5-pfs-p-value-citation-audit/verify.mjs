import fs from 'node:fs';
function verify(d) {
  const {csco, beijing, author} = d.entries;
  const cents = s => {
    if (!/^0\.\d{2}$/.test(s)) throw new Error('Unexpected P format');
    return Number(s.slice(2));
  };
  const equal = (a,b) => JSON.stringify(a) === JSON.stringify(b);
  const total = a => a.reduce((x,y)=>x+y,0);
  const out = {
    sameMedian: [csco,beijing].every(x=>equal(x.medianMonths,author.medianMonths)),
    sameMedianCI: [csco,beijing].every(x=>equal(x.medianCI95,author.medianCI95)),
    sameHR: [csco,beijing].every(x=>x.hr===author.hr),
    sameCSCOHRCI: equal(csco.hrCI95,author.hrCI95),
    pValues: [csco.p,beijing.p,author.p],
    pDifference: (cents(csco.p)-cents(author.p))/100,
    hospitalAgreesWithAuthor: beijing.p===author.p,
    randomized: total(author.itt),
    safety: total(author.safety),
    sameCSCOPopulations: equal(csco.itt,author.itt)&&equal(csco.safety,author.safety),
    sameHospitalRandomized: beijing.randomizedTotal===total(author.itt),
    domesticPagesPredateCorrection: [csco,beijing].every(x=>x.date<d.correction.publishedOnline)
  };
  if (!out.sameMedian || !out.sameMedianCI || !out.sameHR || !out.sameCSCOHRCI || out.pDifference !== .10 || !out.hospitalAgreesWithAuthor || out.randomized !== 267 || out.safety !== 259 || !out.sameCSCOPopulations || !out.sameHospitalRandomized || !out.domesticPagesPredateCorrection) throw new Error('Publication crosswalk check failed');
  return out;
}
const d=JSON.parse(fs.readFileSync(new URL('./evidence.json',import.meta.url),'utf8'));
process.stdout.write(JSON.stringify(verify(d),null,2)+'\n');
