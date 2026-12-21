"""Recalculate adult parotid adenocarcinoma aggregate reporting. Python 3 stdlib."""
import json
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from math import erfc, log, sqrt
from statistics import NormalDist

N = 446
TAB1 = [[344,209,46.9],[345,237,53.1],[347,157,35.2],[348,289,64.8],[350,371,83.2],[351,44,9.9],[352,31,6.9],[354,199,44.6],[355,247,55.4],[357,165,37],[358,281,63],[360,25,5.6],[361,122,27.4],[362,221,49.6],[363,78,17.4],[365,100,22.4],[366,119,26.7],[367,88,19.7],[368,139,31.2],[370,219,49.1],[371,79,17.7],[372,142,31.8],[373,6,1.4],[375,403,90.4],[376,43,9.6],[378,77,17.3],[379,62,13.9],[380,69,15.5],[381,238,53.3],[383,37,8.3],[384,409,91.7],[386,127,28.5],[387,319,71.5],[389,344,77.1],[390,102,22.9]]
TAB2 = [["age",["<0.001",0.55,0.414,0.73],[".060",0.736,0.534,1.014]],["sex",[".630",0.926,0.676,1.268],[".592",1.104,0.77,1.584]],["G2",[".379",1.701,0.521,5.549],[".677",1.478,0.346,6.311]],["G3",[".093",2.716,0.847,8.712],[".366",2.731,0.656,11.362]],["G4",[".280",1.933,0.584,6.4],[".577",1.732,0.4,7.49]],["T2",[".056",1.671,0.987,2.828],[".057",1.931,0.981,3.804]],["T3",["<0.001",2.578,1.502,4.425],[".001",3.117,1.573,6.179]],["T4",["<0.001",3.276,1.989,5.394],["<0.001",4.282,2.264,8.1]],["N1",[".054",1.464,0.993,2.158],[".067",1.546,0.97,2.461]],["N2",["<0.001",1.861,1.31,2.645],["<0.001",2.459,1.635,3.698]],["N3",[".013",2.957,1.253,6.979],[".005",3.961,1.52,10.318]],["M1",[".004",1.99,1.238,3.119],[".002",2.172,1.328,3.552]]]
BLOCKS = [
    ("age",343,345), ("sex",346,348), ("race",349,352),
    ("laterality",353,355), ("marital_status",356,358), ("grade",359,363),
    ("T",364,368), ("N",369,373), ("M",374,376), ("stage",377,381),
    ("surgery",382,384), ("radiotherapy",385,387), ("chemotherapy",388,390)
]

def pct(k, n=N, digits=1):
    return Decimal(100*k).__truediv__(Decimal(n)).quantize(
        Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)

t1_grouped = defaultdict(list)
for line, count, printed in TAB1:
    name = next(label for label, lo, hi in BLOCKS if lo <= line <= hi)
    t1_grouped[name].append((line, count, Decimal(str(printed))))

assert all(sum(v[1] for v in group) == N for group in t1_grouped.values())
diff = []
for label, group in t1_grouped.items():
    for ind, (line, count, printed) in enumerate(group):
        recomputed = pct(count)
        if printed != recomputed:
            resid = 100 - sum((v[2] for v in group[:ind]), Decimal(0))
            diff.append({"category_block":label,"snapshot_line":line,"count":count,
                         "printed_pct":float(printed),"ordinary_rounding_pct":float(recomputed),
                         "is_last_cell":ind==len(group)-1,
                         "closure_residual_after_prior_prints":float(resid),
                         "matches_closure_residual":printed==resid})
assert len(TAB1) == 35 and len(diff) == 4
assert all(row["is_last_cell"] and row["matches_closure_residual"] for row in diff)
compatible_numerators_9170 = [k for k in range(N+1) if pct(k,digits=2)==Decimal("91.70")]
assert compatible_numerators_9170 == [409]

EPS = .0005
CRIT = NormalDist().inv_cdf(.975)

def wald(h, lo, hi):
    # This symmetry identity does not depend on the common Wald quantile.
    low_center = sqrt((lo-EPS)*(hi-EPS))
    high_center = sqrt((lo+EPS)*(hi+EPS))
    point_lo, point_hi = h-EPS,h+EPS
    out = {
        "center_from_printed_endpoints":sqrt(lo*hi),
        "possible_center_from_rounding": [low_center, high_center],
        "printed_point_rounding_interval": [point_lo, point_hi],
        "possible_log_wald_symmetry": max(point_lo,low_center) <= min(point_hi,high_center)
    }
    se=log(hi/lo)/(2*CRIT)
    se_lo=log((hi-EPS)/(lo+EPS))/(2*CRIT)
    se_hi=log((hi+EPS)/(lo-EPS))/(2*CRIT)
    absolutes=[abs(log(point_lo)),abs(log(point_hi))]
    z_min=(0 if point_lo <= 1 <= point_hi else min(absolutes))/se_hi
    z_max=max(absolutes)/se_lo
    out.update({
        "ordinary_95ci_width_implied_se":se,
        "ordinary_95ci_width_implied_two_sided_p_using_printed_point":erfc(abs(log(h))/(sqrt(2)*se)),
        "ordinary_95ci_width_point_p_rounding_envelope_if_center_tested_separately":[
            erfc(z_max/sqrt(2)),erfc(z_min/sqrt(2))]})
    return out

triplets=[]
for label, os, css in TAB2:
    for endpoint, (p,h,lo,hi) in zip(("OS","CSS"),(os,css)):
        triplets.append({"endpoint":endpoint,"category_row":label,"printed_p":p,"printed_hr":h,
                         "printed_ci":[lo,hi],**wald(h,lo,hi)})
asyms=[r for r in triplets if not r["possible_log_wald_symmetry"]]
assert len(triplets)==24 and len(asyms)==1
assert (asyms[0]["category_row"],asyms[0]["endpoint"])==("M1","OS")
m1 = {r["endpoint"]:r for r in triplets if r["category_row"]=="M1"}
assert m1["OS"]["ordinary_95ci_width_point_p_rounding_envelope_if_center_tested_separately"][0]>.001
assert m1["CSS"]["possible_log_wald_symmetry"]

output={
  "cohort": {"n":N,"age_inclusion_min":18,"years":[2004,2016],"site_printed":"C07.9","morphology_printed":"8140/3"},
  "prose_to_table_1_and_table_3": {
    "radiotherapy_reported_in_text_pct_and_numerator":[91.70,319],
    "radiotherapy_pct_from_319_of_446":float(pct(319,digits=2)),
    "radiotherapy_table_1_pct":71.5,
    "integer_numerators_compatible_with_91_70_pct_at_n446":compatible_numerators_9170,
    "surgery_count_and_table_pct":[409,91.7],
    "surgery_pct_from_409_of_446":float(pct(409,digits=2)),
    "radiotherapy_and_other_before_matching":[319,127],
    "same_groups_after_matching":[97,97],
    "positive_nodal_status_control_from_227_of_446_pct":float(pct(227))
  },
  "table_1_percentage_audit":{
    "tested_cells":len(TAB1),"ordinary_match":len(TAB1)-len(diff),
    "all_13_block_counts_sum_to_n446":True,
    "four_last_category_closure_residuals":diff
  },
  "table_2_Cox_reporting_audit":{
    "clinical_non_intervention_triplets_checked":len(triplets),
    "center_symmetry_possible_count":len(triplets)-len(asyms),
    "OS_M1_and_CSS_same_row":m1,
    "OS_M1_min_gap_in_hr_units":m1["OS"]["printed_point_rounding_interval"][0]-m1["OS"]["possible_center_from_rounding"][1],
    "prose_OS_M_factor_p":"<0.001","table_OS_M1_p":".004",
    "prose_and_table_CSS_M_p":".002"
  },
  "citation_fingerprint":{
    "effect_labels":["OS C-index","CSS C-index"],
    "values_in_original_and_later_citation":[.747,.780],
    "original_scope":"adult parotid gland adenocarcinoma NOS",
    "later_discussion_phrase":"salivary gland adenocarcinoma patients"
  }
}
print(json.dumps(output, indent=2, ensure_ascii=False))
