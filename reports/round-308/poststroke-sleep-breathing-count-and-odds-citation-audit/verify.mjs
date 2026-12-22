// Published aggregates only. The two table rows are referred to as tiers 甲 and 乙.
const data = {
  "guo": {
    "n": 183,
    "age_eligible": [
      18,
      85
    ],
    "class_sizes": [
      38,
      76,
      48,
      21
    ],
    "table3": [
      {
        "tier": "甲",
        "four_cells": [
          31,
          69,
          45,
          20
        ],
        "printed_total": 165
      },
      {
        "tier": "乙",
        "four_cells": [
          19,
          49,
          41,
          20
        ],
        "printed_total": 129
      }
    ],
    "table4": [
      {
        "tier": "甲",
        "events_in_moderate_severe": 66,
        "moderate_severe_denominator": 69,
        "all_in_tier": 166,
        "other_total": 114
      },
      {
        "tier": "乙",
        "events_in_moderate_severe": 61,
        "moderate_severe_denominator": 69,
        "all_in_tier": 130,
        "other_total": 114
      }
    ]
  },
  "study49": {
    "wake_up": {
      "n": 40,
      "questionnaire_classified": 29
    },
    "other": {
      "n": 67,
      "questionnaire_classified": 30
    },
    "printed_regression_OR": 3.25,
    "published_CI_95": [
      1.397,
      8.38
    ]
  }
};
const sum=a=>a.reduce((s,x)=>s+x,0);
const classifyCells = (g, typeN) => ({
  tier_total:sum(g),
  tier_moderate_severe:g[2]+g[3],
  tier_other:g[0]+g[1],
  full_two_groups:[sum(typeN.slice(2)),sum(typeN.slice(0,2))]
});
const g=data.guo;
const table_rows=g.table3.map((x,i)=>{
  const b=g.table4[i];
  if(x.tier!==b.tier)throw new Error("tier mismatch");
  const t3=classifyCells(x.four_cells,g.class_sizes);
  if(x.printed_total!==t3.tier_total)throw new Error("table3 closure mismatch");
  const t4={tier_total:b.all_in_tier,tier_moderate_severe:b.events_in_moderate_severe,
    tier_other:b.all_in_tier-b.events_in_moderate_severe,
    full_two_groups:[b.moderate_severe_denominator,b.other_total]};
  return {tier:x.tier,table3:t3,table4:t4,table4_minus_table3:[
    t4.tier_total-t3.tier_total,t4.tier_moderate_severe-t3.tier_moderate_severe,t4.tier_other-t3.tier_other
  ]};
});
const m=data.study49;
const a=m.wake_up.questionnaire_classified,b=m.wake_up.n-a,c=m.other.questionnaire_classified,d=m.other.n-c;
const result={
  guangzhou:{n:g.n,age_eligibility:g.age_eligible,four_group_sizes:g.class_sizes,total:sum(g.class_sizes),
    OSA_group_percent:100*sum(g.class_sizes.slice(1))/g.n,moderate_severe_group_percent:100*sum(g.class_sizes.slice(2))/g.n,table_rows},
  citation_49:{public_group_counts:{wake_up:[a,b],other:[c,d]},
    group_classification_percent:[100*a/(a+b),100*c/(c+d)],unweighted_sample_proportion_ratio:(a/(a+b))/(c/(c+d)),
    unweighted_sample_odds_ratio:(a*d)/(b*c),source_reports_regression_OR:m.printed_regression_OR,source_reports_CI95:m.published_CI_95}
};
console.log(JSON.stringify(result,null,2));
