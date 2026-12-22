// Reproduce only group-level arithmetic from the two public articles in sources.json.
const round = (x, d = 8) => Number(x.toFixed(d));
const pct = (x, n) => x / n * 100;
function compare2x2(a, n, b, m) {
  const matrix = [[a, n-a], [b, m-b]];
  const totals = [n,m];
  const cols = [a+b,n+m-a-b];
  const x2 = matrix.reduce((s, row, i) => s + row.reduce((t, x, j) => {
    const expect = totals[i]*cols[j]/(n+m);
    return t + (x-expect)**2/expect;
  }, 0), 0);
  const z = Math.sqrt(x2/2);
  let term = z, erfSum = z;
  for (let k=1; k<=24; k++) { term *= -(z*z)/k; erfSum += term/(2*k+1); }
  return {matrix, df:1, chi2:round(x2), p:round(1-(2/Math.sqrt(Math.PI))*erfSum)};
}
const oneCellCandidates = (printed, n) => Array.from({length:n+1},(_,i)=>i)
  .filter(i => pct(i,n).toFixed(2) === printed.toFixed(2));
const nearestThousandthBoundGap = ((268*10-5)-(203*10+5))/1000;
const output = {
  shenzhen:{
    group_sizes:[69,555], group_total:69+555,
    male:{
      printed_counts:[41,320],printed_percent:[50.42,57.66],
      recalculated_percent:[round(pct(41,69)),round(pct(320,555))],
      END_difference_percentage_points:round(pct(41,69)-50.42),
      possible_male_counts_if_50_42_percent_and_n_69:oneCellCandidates(50.42,69),
      printed_test_statistic:0.08,ordinary_Pearson_complete_groups:compare2x2(41,69,320,555)
    },
    positive_control_diabetes:{
      printed_counts:[27,153],printed_percent:[39.13,27.57],
      recalculated_percent:[round(pct(27,69)),round(pct(153,555))],
      printed_test_statistic:4.00,ordinary_Pearson_complete_groups:compare2x2(27,69,153,555)
    }
  },
  henan:{
    n:9114,n_END:1286,END_percent_for_published_seven_day_definition:round(pct(1286,9114)),
    adjusted_OR:2.03,printed_CI_95:[2.68,3.43],printed_lower_minus_point:(268-203)/100,
    upper_ordinary_rounding_boundary_of_point:2.035,
    lower_ordinary_rounding_boundary_of_CI_lower_end:2.675,
    ordinary_rounding_boundary_gap:nearestThousandthBoundGap,
    positive_control:{adjusted_OR:1.22,printed_CI_95:[1.07,1.39],between_printed_bounds:(1.07<=1.22 && 1.22<=1.39)}
  }
};
console.log(JSON.stringify(output,null,2));
