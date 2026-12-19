#!/usr/bin/env python3
"""R93: verify printed clinical aggregates without person-level data."""
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import json
from math import comb
from pathlib import Path

here = Path(__file__).resolve().parent
inp = json.loads((here / "inputs.json").read_text())
orig, fda = inp["primary"], inp["fda"]

def at_precision(n, d, places=1):
    return format((Decimal(100) * n / d).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP), f".{places}f")

def candidates(p, denominator):
    return [n for n in range(denominator + 1) if at_precision(n, denominator) == p]

def fisher_two_sided(a, b, c, d):
    n1, n2, sn = a + b, c + d, a + c
    low, high = max(0, sn-n2), min(sn, n1)
    def prob(i):
        return Fraction(comb(n1, i)*comb(n2, sn-i), comb(n1+n2, sn))
    observed = prob(a)
    return float(sum((prob(i) for i in range(low, high+1) if prob(i) <= observed), Fraction()))

def pct_diff(a, an, b, bn):
    return float(100 * (Fraction(a,an) - Fraction(b,bn)))

def coverage(counts, ranks):
    return {"n": counts, "total":sum(counts), "pct": [at_precision(x,y,4) for x,y in zip(counts,ranks)],
            "overall_pct":at_precision(sum(counts),sum(ranks),4)}

n1, n2 = orig["randomized"]
c1, c2 = orig["completed_fig1"]
q1, q2 = orig["discontinued_fig1"]
assert c1+q1 == n1 and c2+q2 == n2 and c1+c2 == fda["completed_detailed_figure"] == 410
assert n1 + c2 != 442 and c1+n2 == 442
assert fda["completed_arm_table_each"] == orig["completed_fig1"]
coverage_rows = {
 "completion": orig["completed_fig1"], "discontinued": orig["discontinued_fig1"],
 "adverse_event_discontinuation": orig["discontinued_due_to_adverse_events_fig1"],
 "at_least_one_primary_efficacy_post_baseline": orig["efficacy_any_primary_pp2513"],
 "CGIC_primary_analysis_mix": orig["week24_CGIC_analysis_figure2B"],
 "ADAS_cog_primary_analysis_mix": orig["week24_ADAS_cog_analysis_table2"],
 "retrieved_dropouts": fda["retrieved_dropouts"], "named_OC_pool": fda["generic_oc_analysis_set"],
 "ADAS_cog_week24_while_on_treatment_OC": fda["week24_observed_ADAS_cog"],
 "CGIC_week24_while_on_treatment_OC": fda["week24_observed_CGIC"]
}
coverages = {key: coverage(values,orig["randomized"]) for key,values in coverage_rows.items()}
a1,a2=orig["discontinued_due_to_adverse_events_fig1"]
retained_plus_retrieved=[c1+fda["retrieved_dropouts"][0],c2+fda["retrieved_dropouts"][1]]

cf1,cf2=orig["female_table1"]
cm1,cm2=orig["male_from_female_and_total"]
assert [cf1+cm1,cf2+cm2] == orig["randomized"]
wf1,wf2=fda["statistical_paragraph_female"]
assert wf1==cf1 and wf2==cm2 and cf1+cf2==fda["statistical_paragraph_total_female"]
dna,dnb=orig["week24_CGIC_analysis_figure2B"]
individual_cells=[]
for n, pcts in zip((dna, dnb),orig["cgic_fig2B_printed_pct"]):
    cell_candidates=[candidates(p,n) for p in pcts]
    assert all(len(x)==1 for x in cell_candidates)
    observed=[x[0] for x in cell_candidates]
    assert sum(observed)==n
    individual_cells.append(observed)
country_cols=[sum(r[i] for r in fda["cgic_fda_country_strata"]) for i in range(1,5)]
assert country_cols == [dna,sum(individual_cells[0][:3]),dnb,sum(individual_cells[1][:3])]

groups={"any_improvement":[0,1,2], "moderate_or_marked_improvement":[0,1],
        "any_worsening":[4,5,6], "moderate_or_marked_worsening":[5,6]}
aggregates={}
for label, selections in groups.items():
    counts=[sum(row[index] for index in selections) for row in individual_cells]
    published=orig["cgic_text_aggregates"][label]
    exact=[at_precision(a,n) for a,n in zip(counts,(dna,dnb))]
    sum_of_labels=[str(sum(Decimal(row[i]) for i in selections)) for row in orig["cgic_fig2B_printed_pct"]]
    assert published == sum_of_labels
    checker=[candidates(val,n) for val,n in zip(published,(dna,dnb))]
    a,b=counts
    diff=pct_diff(a,dna,b,dnb)
    extremes=[pct_diff(a,n1,b+(n2-dnb),n2),pct_diff(a+(n1-dna),n1,b,n2)]
    aggregates[label]={"count":counts,"text":published,"rounded_after_pooling_counts":exact,
                       "sum_of_printed_rounded_bars":sum_of_labels,
                       "candidate_numerators_for_published_value":checker,
                       "risk_difference_pp_as_analyzed":round(diff,8),
                       "crude_fisher_two_sided_as_analyzed":round(fisher_two_sided(a,dna-a,b,dnb-b),9),
                       "extreme_bounds_pp_only_randomized_missing_from_cgic_set":list(map(lambda x:round(x,8),extremes))}
out={
 "coverage":coverages,
 "format_and_provenance":{
  "riva_and_placebo_summary_442_as_pct":at_precision(442,n1+n2,4),
  "completed_rate_inflation_pp":round(pct_diff(442,n1+n2,c1+c2,n1+n2),8),
  "difference_patients":442-c1-c2,"equals_placebo_discontinued":(442-c1-c2)==q2,
  "actual_female":[cf1,cf2],"printed_FDA_female_sum":wf1+wf2,"printed_FDA_female_total":fda["statistical_paragraph_total_female"],
  "FDA_extra_if_female_placebo_117_used":wf2-cf2,"FDA_CGIC_week24_country_totals_n1_events1_n2_events2":country_cols
 },
 "CGIC_category_count":individual_cells,
 "CGIC_aggregates":aggregates,
 "positive_controls":{
  "FDA_actual_completed_plus_retrieved":retained_plus_retrieved,
  "FDA_EMA_remaining_after_completion_and_rdo":[n1-retained_plus_retrieved[0],n2-retained_plus_retrieved[1]],
  "discontinuation_due_to_AE_risk_difference_pp":round(pct_diff(a1,n1,a2,n2),8),
  "discontinuation_due_to_AE_risk_ratio":round(float(Fraction(a1,n1)/Fraction(a2,n2)),8),
  "discontinuation_due_to_AE_Fisher_two_sided":round(fisher_two_sided(a1,n1-a1,a2,n2-a2),9),
  "giladi_completion_pct":at_precision(inp["giladi_open_label"]["completed"],inp["giladi_open_label"]["treated"],4),
  "PD_MCI_assessment_completion_pct":at_precision(inp["mamikonyan_pd_mci"]["both_assessments"],inp["mamikonyan_pd_mci"]["randomized"],4)
 }
}
print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))
