#!/usr/bin/env python3
"""R165 controls on printed clinical aggregates only."""
import json
from math import erfc, log, sqrt
from statistics import NormalDist

# Triples in their published locations.
table = {"I":[.026,[.002,.400],.009], "II":[.025,[.002,.347],.006],
         "adjuvant":[.221,[.070,.691],.009]}
prose = {"I":[.025,[.002,.347],.006], "II":[.026,[.002,.400],.009],
         "adjuvant":[.221,[.070,.691],.009]}
match = [[prose[a]==table[b] for b in ["I","II"]] for a in ["I","II"]]
assert match == [[False,True],[True,False]]
assert prose["adjuvant"] == table["adjuvant"]


def wald_rounding_range(stat):
    """Wald P at vertices of log-endpoint rectangle clipped by printed HR."""
    h, (l,u), shown_p = stat
    e=.0005
    lo=[log(l-e),log(u-e),2*log(h-e)]
    hi=[log(l+e),log(u+e),2*log(h+e)]
    a=[lo[0],hi[0]]
    b=[lo[1],hi[1]]
    m=[lo[2],hi[2]]
    candidates = [(x,y) for x in a for y in b] + [(x,s-x) for x in a for s in m] + [(s-y,y) for y in b for s in m]
    tol=1e-13
    vs=[(x,y) for x,y in candidates if lo[0]-tol<=x<=hi[0]+tol and
        lo[1]-tol<=y<=hi[1]+tol and lo[2]-tol<=x+y<=hi[2]+tol and x<y]
    assert vs
    z975 = NormalDist().inv_cdf(.975)
    p=[erfc(z975*abs(x+y)/(y-x)/sqrt(2)) for x,y in vs]
    return {"p_range_nearest_coordinate_sensitivity":[min(p),max(p)],
            "p_compatible_printed":min(p)<shown_p+e and max(p)>=shown_p-e}


control={k:wald_rounding_range(v) for k,v in table.items()}
assert all(v["p_compatible_printed"] for v in control.values())
assert control["I"]["p_range_nearest_coordinate_sensitivity"][0] > control["II"]["p_range_nearest_coordinate_sensitivity"][1]

stage_sizes=[24,5,16]
resected=[24,0,1]
other=[n-r for n,r in zip(stage_sizes,resected)]
assert sum(stage_sizes)==45 and sum(resected)==25 and sum(other)==20
coverage = {s:{"total":n,"resected":r,"other":o,"both_statuses_present":bool(r and o)}
            for s,n,r,o in zip(["localized","locally_advanced","metastatic"],stage_sizes,resected,other)}
assert sum(v["both_statuses_present"] for v in coverage.values())==1

print(json.dumps(
    {"localized_stage_Cox":{"strata_used_total_n":24,"reference":"III","prose":prose,
      "table":table,"stage_I_II_row_match_prose_by_table":match,
      "adjacent_adjuvant_row_exact_match":table["adjuvant"]==prose["adjuvant"],
      "ordinary_wald_precision_control":control},
     "domestic_bilingual":{"population_n":14,"pure_and_mixed":[9,5],
       "followup_printed_endpoints_months":[6,58],
       "CN_DFS_statistic":"mean","EN_DFS_statistic":"median","both_months":16},
     "seer_original_vs_quoted":{"cohort_size_both":672,"male_pct_both":54,
       "overall_median_os_months_both":47,"mean_age_source_and_quote":[56,57]},
     "resection_coverage":{"clinical_status_by_resection":coverage,
       "pct_localized_resected_vs_other":[100*24/25,0.0],
       "pooled_median_os_months_resected_vs_other":[36.6,8.5],
       "localized_only_median_os_months":36.6},
     "subtype_case_definition":{"published_DING_PURE_MIXED":[9,5],
       "published_ZHOU_PURE_MIXED":[38,7]}},sort_keys=True,indent=2))
