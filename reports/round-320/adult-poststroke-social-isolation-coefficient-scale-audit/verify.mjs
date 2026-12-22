// Recompute only published aggregate fields from Chinese Nursing Research 40(13):2250–2257.
const B = -1.043, SE = .314, beta = -.109, t = -3.317, sdX = 6.11, sdY = 9.75;
const ends = (v, d) => [v - .5*10**(-d), v + .5*10**(-d)];
const range = values => [Math.min(...values), Math.max(...values)];
const roundedB = ends(B, 3), roundedSE = ends(SE, 3);
const betaRange = range(roundedB.flatMap(b => ends(sdX, 2).flatMap(x => ends(sdY, 2).map(y => b*x/y))));
const printedBetaRange = ends(beta, 3);
const tRange = range(roundedB.flatMap(b => roundedSE.map(s => b/s)));
const printedTRange = ends(t, 3);
const overlap = (a,b) => Math.min(a[1],b[1]) > Math.max(a[0],b[0]);
console.log(JSON.stringify({
  published_aggregate_values: {B, SE, beta, t, sdX, sdY},
  ordinary_same_sample_same_raw_scale_beta: B*sdX/sdY,
  candidate_rounded_beta_range: betaRange,
  printed_beta_rounding_range: printedBetaRange,
  beta_intervals_overlap: overlap(betaRange, printedBetaRange),
  ordinary_same_row_t: B/SE,
  candidate_rounded_t_range: tRange,
  printed_t_rounding_range: printedTRange,
  t_intervals_overlap: overlap(tRange, printedTRange)
}, null, 2));
