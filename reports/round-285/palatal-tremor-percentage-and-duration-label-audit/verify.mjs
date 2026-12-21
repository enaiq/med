// node verify.mjs > results.json
// Published group summaries only. No individual data or medical decision rules.
const x = {
  "india": {
    "doi": "10.1002/mdc3.13173",
    "n": 22,
    "symptomatic": 17,
    "essential": 5,
    "eyeMovementCount": 13,
    "eyeMovementPct": 75,
    "ageEssential": [
      24.6,
      22.6
    ],
    "ageSymptomatic": [
      41.5,
      37
    ],
    "printedDurationMeans": [
      4.4,
      2.1
    ],
    "printedDurationSds": [
      7.6,
      2
    ]
  },
  "kyoto": {
    "doi": "10.5334/tohm.1283",
    "n": 20,
    "onsetAgeRange": [
      22,
      63
    ],
    "mean": 39.7,
    "sd": 13.7
  }
};
const round6 = v => +v.toFixed(6);
const rounded = a => a.map(round6);
const i = x.india, k = x.kyoto;
const pct = (a,b) => a*100/b;
const lowerOpen = 100*i.eyeMovementCount/(i.eyeMovementPct + .5);
const upperClosed = 100*i.eyeMovementCount/(i.eyeMovementPct - .5);
const integerCandidates = Array.from({length:Math.max(0,Math.floor(upperClosed)-Math.floor(lowerOpen))},(_,j)=>j+Math.floor(lowerOpen)+1);
const ageDelta = ([observationAge,onsetAge])=>observationAge-onsetAge;
const ageInterval = a=>[ageDelta(a)-.10,ageDelta(a)+.10];
const pointInterval = m=>[m-.05,m+.05];
const overlap = (a,b)=>Math.max(a[0],b[0])<Math.min(a[1],b[1]);
const e = ageInterval(i.ageEssential), s = ageInterval(i.ageSymptomatic);
const d1 = pointInterval(i.printedDurationMeans[0]), d2 = pointInterval(i.printedDurationMeans[1]);
const o = {
  india_print_counts: {total:i.n,spt:i.symptomatic,ept:i.essential,spt_percent:round6(pct(i.symptomatic,i.n)),add_up:i.symptomatic+i.essential===i.n},
  same_report_eye_movement: {
    printed_count:i.eyeMovementCount, printed_integer_percent:i.eyeMovementPct,
    all_spt_denominator:i.symptomatic, percent_if_all_spt:round6(pct(i.eyeMovementCount,i.symptomatic)),
    denominator_lower_open_upper_closed_under_half_up:rounded([lowerOpen,upperClosed]), integer_denominators:integerCandidates,
    hypothetical_12_over_16_percent:pct(12,16)
  },
  duration_role_comparison_if_same_people_and_time_origins: {
    ept_difference_of_reported_age_means:round6(ageDelta(i.ageEssential)),
    spt_difference_of_reported_age_means:round6(ageDelta(i.ageSymptomatic)),
    ept_age_difference_enclosure:rounded(e),spt_age_difference_enclosure:rounded(s),
    first_printed_duration_enclosure:rounded(d1), second_printed_duration_enclosure:rounded(d2),
    as_printed_role_ept_first_spt_second:{ept:overlap(e,d1),spt:overlap(s,d2)},
    reverse_number_role_ept_second_spt_first:{ept:overlap(e,d2),spt:overlap(s,d1)}
  },
  independent_kyoto_adult_group:k
};
if (!o.india_print_counts.add_up || integerCandidates.length || o.duration_role_comparison_if_same_people_and_time_origins.as_printed_role_ept_first_spt_second.ept || o.duration_role_comparison_if_same_people_and_time_origins.as_printed_role_ept_first_spt_second.spt || !o.duration_role_comparison_if_same_people_and_time_origins.reverse_number_role_ept_second_spt_first.ept || !o.duration_role_comparison_if_same_people_and_time_origins.reverse_number_role_ept_second_spt_first.spt || k.onsetAgeRange[0]<18) throw Error('published arithmetic check changed');
console.log(JSON.stringify(o,null,2));
