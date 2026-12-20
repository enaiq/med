#!/usr/bin/env python3
"""Recompute published aggregate constraints; Python standard library only."""
from fractions import Fraction as F
from math import comb, exp
from json import dumps


def pct(n, d):
    return F(100 * n, d)


def rounded(value, places=1):
    scaled = value * 10**places
    return (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)


def denominators(n, published_tenths):
    lower = F(2 * published_tenths - 1, 20)
    upper = F(2 * published_tenths + 1, 20)
    # A positive rounded percentage implies a finite upper bound on d.
    return [d for d in range(n, int(F(100*n, 1)/lower)+1)
            if lower <= pct(n, d) < upper]


def matrix(rows, col_totals):
    by_year = [sum(row[i] for row in rows) for i in range(4)]
    row_remaining = [r[-1] - sum(r[:-1]) for r in rows]
    return {"sum_rows": by_year, "printed_columns": col_totals,
            "column_sum_minus_print": [u-v for u,v in zip(by_year,col_totals)],
            "total_minus_known_years_by_row": row_remaining}


def binary_chi(rows):
    grand = sum(sum(row) for row in rows)
    col = [sum(r[i] for r in rows) for i in range(2)]
    terms = []
    for row in rows:
        for observed, total in zip(row, col):
            expected = F(sum(row)*total, grand)
            terms.append((observed - expected)**2 / expected)
    return sum(terms)


def exact_three_by_two(rows):
    sizes = [sum(r) for r in rows]
    deaths = sum(r[1] for r in rows)
    observed_weight = comb(sizes[0], rows[0][1])*comb(sizes[1], rows[1][1])*comb(sizes[2], rows[2][1])
    weights = []
    for a in range(min(sizes[0], deaths)+1):
        for b in range(min(sizes[1], deaths-a)+1):
            c = deaths-a-b
            if 0 <= c <= sizes[2]:
                weights.append(comb(sizes[0],a)*comb(sizes[1],b)*comb(sizes[2],c))
    assert sum(weights) == comb(sum(sizes), deaths)
    return F(sum(w for w in weights if w <= observed_weight), sum(weights)), len(weights)


YEAR=[128,722,258,1119]
HIST=[[106,577,199,890],[16,116,59,189],[6,29,5,40]]
CHEMO=[[71,376,136,588],[17,234,89,339],[40,112,33,192]]
ANTI=[[1,33,32,63],[1,30,7,40],[5,19,5,31]]
HER2=[7,82,44,134]
CTRL={
    "age": ([[87,421,137,645],[34,300,121,455],[7,1,0,19]],YEAR),
    "stage": ([[1,22,16,39],[24,143,46,213],[52,263,105,424],[27,137,48,216],[6,52,16,75],[18,105,27,152]],YEAR),
    "grade": ([[2,26,17,45],[37,329,125,496],[18,113,39,170],[71,254,77,408]],YEAR),
    "primary_breast_surgery": ([[119,641,230,1000],[7,31,5,43],[1,34,17,53],[1,16,6,23]],YEAR),
    "axillary_surgery": ([[10,154,100,265],[112,459,125,705],[4,81,25,110],[2,28,8,39]],YEAR),
    "radiotherapy": ([[25,178,60,264],[60,424,174,658],[43,120,24,197]],YEAR),
    "endocrine_HR_positive": ([[89,458,168,716],[9,92,32,133],[16,84,35,142]],[114,634,235,991]),
}
national={k:matrix(rows,tot) for k,(rows,tot) in {
    "histology":(HIST,YEAR),"chemotherapy":(CHEMO,YEAR),"anti_HER2_in_HER2_positive":(ANTI,HER2),
    **CTRL}.items()}
assert national["histology"]["total_minus_known_years_by_row"]==[8,-2,0]
assert national["histology"]["column_sum_minus_print"]==[0,0,5,0]
assert national["chemotherapy"]["total_minus_known_years_by_row"]==[5,-1,7]
assert national["anti_HER2_in_HER2_positive"]["total_minus_known_years_by_row"]==[-3,2,2]
assert all(national[k]["column_sum_minus_print"]==[0,0,0,0] and
           min(national[k]["total_minus_known_years_by_row"])>=0 for k in CTRL)
candidate=[]
for x in range(YEAR[2]+1):
    h=[HIST[0],[16,116,x,189],HIST[2]]
    trial=matrix(h,YEAR)
    if trial["column_sum_minus_print"]==[0,0,0,0] and min(trial["total_minus_known_years_by_row"])>=0:
        candidate.append(x)
assert candidate==[54]
assert rounded(pct(1000,1119))==894 and rounded(pct(230,258))==891
assert rounded(pct(705,1119))==630 and rounded(pct(264,1119))==236
assert rounded(pct(7751,11522))==673
initial_surgery=[[x[-1] for x in CTRL[k][0]] for k in ("primary_breast_surgery","axillary_surgery")]
comparison_surgery=[[1000,43,53,23],[265,705,110,39]]
assert initial_surgery==comparison_surgery

ck=[[30,2],[2,0],[26,6]]
p63=[[30,2],[2,0],[26,6]]
chi=binary_chi(ck)
assert ck==p63 and chi==binary_chi(p63) and round(float(chi),3)==2.631
ex_p, table_count = exact_three_by_two(ck)
assert round(exp(-float(chi)/2),3)==0.268 and ex_p > F(1,1000)
assert rounded(pct(49,66))==742 and rounded(pct(55,66))==833
assert rounded(pct(54,66),2)==8182

sites=[("lung",12,104),("bone",10,65),("lymph_node",10,65),("liver",5,32),
       ("brain",2,13),("adrenal",1,6),("other",5,43)]
ds={k:denominators(n,p) for k,n,p in sites}
mixed=set.intersection(*(set(ds[k]) for k in ("bone","lymph_node","liver","brain","adrenal")))
all_sites=set.intersection(*(set(d) for d in ds.values()))
control=set(ds["lung"]) & set(ds["other"])
assert sorted(mixed)==[154,155] and not all_sites and control=={115}
assert 115-30==85 and rounded(pct(47,115))==409 and rounded(pct(49,115))==426

assert 9470-sum([2685,5032,133,6])==1614==1129+485
assert 3307+80==3387 and rounded(pct(2875,3387))==849

result={
 "national_36_centers":{
  "screened_included_with_year_missing":[1124,1119,11],
  "whole_cohort_mastectomy_print_percent":89.1,"whole_cohort_mastectomy_percent":float(pct(1000,1119)),
  "late_mastectomy_percent":float(pct(230,258)),
  "positive_control_axillary_percentage":float(pct(705,1119)),
  "positive_control_radiotherapy_percentage":float(pct(264,1119)),
  "tables":national,"late_other_only_if_all_other_count_cells_fixed":candidate},
 "later_comparator":{"aggregate_surgery_matching_cells":sum(map(len,comparison_surgery)),
  "chinese_screened_and_included":[1124,1119],"chinese_results_date":"1988-01–2023-02",
  "abstract_all_cases_years":"1988–2020","american_included":11522,
  "chinese_mastectomy_print_percent":89.1,"american_mastectomy_percent":float(pct(7751,11522))},
 "xijing_66":{"same_tables_live_death":ck,"pearson_chi2":float(chi),"pearson_df":2,
  "pearson_p":exp(-float(chi)/2),"exact_probability_ordered_p":float(ex_p),
  "exact_feasible_tables":table_count,"ck5_6_print_p":0.268,"p63_print_p":"<.001",
  "chief_complaint_text_count_percent":[55,74.2],"chief_complaint_text_recomputed":float(pct(55,66)),
  "chief_complaint_table_count_percent":[54,81.82],"invasive_histology_positive_control":float(pct(49,66))},
 "zhejiang_115":{"site_print":[[k,n,p/10] for k,n,p in sites],
  "site_percent_with_115":{k:float(pct(n,115)) for k,n,p in sites},
  "five_row_common_denominators":sorted(mixed),"all_seven_common_denominators":sorted(all_sites),
  "lung_other_common_denominator":sorted(control),
  "maximum_DFS_table3_eligible_if_same_source":85,"baseline_stage_IV_count":13,
  "abstract_Ki67_high_percent":42.6,"table1_Ki67_high_percent":float(pct(47,115)),
  "positive_control_node_positive_percent":float(pct(49,115))},
 "domestic_models":{
   "su_histology_lower_bound_if_single_code_maps_all_training_to_IDC":3307-2875,
   "su_training_domestic_total_reported_IDC":[3307,80,3387,2875],
   "tian_SEER_total_training_internal_external":[1614,1129,485,44],
   "tian_threshold":0.05,"tian_printed_group_comparison_operator":"<",
 }}
print(dumps(result,ensure_ascii=False,indent=2,sort_keys=True))
