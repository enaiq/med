// Run: node verify.mjs > results.json
// Inputs: Zhu et al., §1.3 and §§2.3–2.4 (published aggregate fields).
const N = 124;
const rows = [
  ["问题解决", 39, 31.5, 40, 32.3, 9.423, ".002"],
  ["沟通交流", 78, 62.9, 73, 58.9, 3.684, ".055"],
  ["角色", 54, 43.5, 59, 47.6, 11.391, ".001"],
  ["情感反应", 75, 60.5, 58, 46.8, 16.160, "<.001"],
  ["情感介入", 95, 76.6, 88, 71.0, 12.554, "<.001"],
  ["行为控制", 113, 91.1, 116, 93.5, 12.869, "<.001"],
  ["总体功能", 81, 65.3, 78, 62.9, 18.623, "<.001"],
];
// χ²(1) survival = two-sided standard normal tail at sqrt(χ²).
function sf1(x) {
  const lo = Math.sqrt(x), hi = 12, n = 4096, h = (hi - lo) / n;
  const f = t => Math.sqrt(2 / Math.PI) * Math.exp(-t*t/2);
  let s = f(lo)+f(hi);
  for (let i=1;i<n;i++) s += (i%2 ? 4 : 2) * f(lo + i*h);
  return s*h/3;
}
const d = x => Number(x.toFixed(9));
const comparisons = rows.map(([domain, patient, pctPatient, caregiver, pctCaregiver, printedChi, printedP]) => {
  const diff = Math.abs(patient - caregiver);
  const sum = patient+caregiver;
  // Conditional illustrative analysis treating the two margins as independent samples.
  const independentChi = 2*N*diff*diff/(sum*(2*N-sum));
  const printedTail = sf1(printedChi);
  return {
    domain,
    reported: {patient, pctPatient, caregiver, pctCaregiver, chiSquare:printedChi, pLabel:printedP},
    proportionsAtOneDecimal: [patient,caregiver].map(x=>Number((100*x/N).toFixed(1))),
    absMarginalDifference: diff,
    ordinaryPairedMarginalChiSquareUpperBound: diff,
    printedAbovePairedBound: printedChi>diff,
    twoIndependentMarginsPearson: {chiSquare:d(independentChi), pDf1:d(sf1(independentChi))},
    printedStatisticTailPIfDf1: d(printedTail),
    printedPAtDisplayPrecision: printedP.startsWith("<") ? printedTail < .001 : Number(printedTail.toFixed(3)) === Number(printedP)
  };
});
if (comparisons.filter(x=>x.printedAbovePairedBound).length !== 5 ||
    !comparisons.every(x=>x.printedPAtDisplayPrecision && x.reported.chiSquare.toFixed(3) !== x.twoIndependentMarginsPearson.chiSquare.toFixed(3) &&
      x.proportionsAtOneDecimal[0]===x.reported.pctPatient && x.proportionsAtOneDecimal[1]===x.reported.pctCaregiver)) throw Error("aggregate check");
console.log(JSON.stringify({pairs:N, comparisons, symptom: {count:54, denom:N, pct:d(5400/N)}, questionnaire: {submitted:142, excluded:18, retained:142-18, pctRetained:d(100*N/142)}}, null, 2));
