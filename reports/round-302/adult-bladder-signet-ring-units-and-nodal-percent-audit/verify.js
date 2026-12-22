"use strict";

// Reproduce the checks from official published group-level fields.
const msPerDay = 86400000;
const firstYearStart = Date.UTC(2004, 0, 1);
const dayAfterPublicationStart = Date.UTC(2020, 4, 16);
const displayedYearDayCount = (dayAfterPublicationStart - firstYearStart) / msPerDay;
const meanGregorianYearDays = 365.2425;
const liberalYears = displayedYearDayCount / meanGregorianYearDays;
const nearestHundredth = (x) => x.toFixed(2);
const duration = (center, sd, median, q1, q3) => ({
  published_center: center,
  published_sd: sd,
  published_median: median,
  published_iqr: [q1, q3],
  center_above_bound_even_at_rounding_min: center - 0.005 > liberalYears,
  median_above_bound_even_at_rounding_min: median - 0.005 > liberalYears,
  q3_above_bound_even_at_rounding_min: q3 - 0.005 > liberalYears
});

const stage = [
  ["N0",197,6115],
  ["N1",41,1293],
  ["N2",54,1703],
  ["N3",3,95],
  ["Unknown",22,694]
];
const n = 317;
const k = stage[0][1], p = stage[0][2];
// To display p hundredths of a percent, (2p-1)*n <= 20000*k < (2p+1)*n.
const scaledNumerator = 20000*k;
const strictLower = scaledNumerator/(2*p+1);
const inclusiveUpper = scaledNumerator/(2*p-1);
const feasible = [];
for (let d=Math.floor(strictLower)+1;d<=Math.floor(inclusiveUpper);d++) {
  if ((2*p-1)*d <= scaledNumerator && scaledNumerator < (2*p+1)*d) feasible.push(d);
}

const data = {
  jin: {
    cohort_window: [2004,2016],
    published_date: "2020-05-15",
    earliest_possible_calendar_start: "2004-01-01T00:00:00Z",
    latest_conservative_end_exclusive: "2020-05-16T00:00:00Z",
    liberal_calendar_bound_days: displayedYearDayCount,
    mean_gregorian_year_days: meanGregorianYearDays,
    liberal_year_bound: Number(liberalYears.toFixed(9)),
    table_unit: "years",
    published_group_sizes: {SRCC:318, UC:57444},
    SRCC: duration(22.28,27.28,12,5,27.75),
    UC: duration(37.73,38.54,23,7,58),
    nci_dictionary_variable_144: "Survival months"
  },
  ma: {
    cohort_window: [2004,2016],
    n,
    n_stage_count_sum: stage.reduce((sum, [,count])=>sum+count,0),
    printed_percent_sum: nearestHundredth(stage.reduce((sum, [,,printed])=>sum+printed,0)/100),
    stage_rows: stage.map(([label,count,printed])=>({
      label,
      count,
      printed_percent: nearestHundredth(printed/100),
      recomputed_percent: nearestHundredth(100*count/n),
      reproduces_on_n317: (2*printed-1)*n <= 20000*count && 20000*count < (2*printed+1)*n
    })),
    fixed_n0_count_implied_denominator_interval: {
      open_lower: Number(strictLower.toFixed(9)),
      closed_upper: Number(inclusiveUpper.toFixed(9)),
      compatible_integers: feasible
    },
    methods_and_table1_age_bands: ["<50","50–64","65–79","≥80"],
    table2_middle_age_labels: ["50–64","64–79"],
    shared_printed_age_boundary: 64,
    reference_to_jin_number: 8
  }
};
if (data.jin.liberal_calendar_bound_days !== 5980 ||
    !data.jin.SRCC.center_above_bound_even_at_rounding_min ||
    !data.jin.UC.q3_above_bound_even_at_rounding_min ||
    data.ma.n_stage_count_sum !== 317 ||
    data.ma.printed_percent_sum !== "99.00" ||
    data.ma.stage_rows[0].recomputed_percent !== "62.15" ||
    data.ma.stage_rows[0].reproduces_on_n317 ||
    !data.ma.stage_rows.slice(1).every(x=>x.reproduces_on_n317) ||
    feasible.length !== 0) throw Error("Published group-level inputs failed the audit checks.");
console.log(JSON.stringify(data, null, 2));
