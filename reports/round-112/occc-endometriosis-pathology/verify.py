#!/usr/bin/env python3
"""Recompute only published aggregate counts and a toy time-origin model."""
import json
from fractions import Fraction
from math import comb, erfc, exp, log, sqrt

def vector_sum(a, b):
    assert len(a) == len(b)
    return [x + y for x, y in zip(a, b)]

def category_shift_lower(a, b):
    assert sum(a) == sum(b)
    return sum(abs(x-y) for x,y in zip(a,b)) // 2

def table2(a, b, c, d):
    n = a + b + c + d
    denom = (a+b)*(c+d)*(a+c)*(b+d)
    diff = abs(a*d-b*c)
    chi = n*diff**2/denom
    yates = n*max(diff-n/2, 0)**2/denom
    def w(x):
        return comb(a+c,x)*comb(b+d,a+b-x)
    observed = w(a)
    feasible = range(max(0,a-d),min(a+b,a+c)+1)
    fisher = Fraction(sum(w(x) for x in feasible if w(x)<=observed),comb(n,a+b))
    return {"cells": [[a,b],[c,d]], "pearson_chisq": round(chi, 10),
            "pearson_p": round(erfc(sqrt(chi/2)), 10),
            "yates_p": round(erfc(sqrt(yates/2)), 10),
            "fisher_two_sided_p": round(float(fisher), 10)}

def global_chi_3x2(tab):
    n = sum(sum(row) for row in tab)
    totals = [sum(row[i] for row in tab) for i in [0,1]]
    stats = sum((v-e)**2/e for row in tab for v,e in zip(row, (sum(row)*t/n for t in totals)))
    return {"cells": tab, "df": 2, "pearson_chisq": round(stats, 10),
            "pearson_p": round(exp(-stats/2), 10)}

def ccbot():
    local = 23
    external = 19
    assert local+external == 42
    rows = {
        "CA125": {"tab1_local":[18,3,2], "tab2_local_endo":[7,0,1], "tab2_local_other":[10,4,1]},
        "CEA": {"tab1_local":[17,4,2], "tab2_local_endo":[7,0,1], "tab2_local_other":[13,0,2]},
        "CA19-9": {"tab1_local":[14,6,3], "tab2_local_endo":[6,1,1], "tab2_local_other":[8,5,2]},
        "FIGO": {"tab1_local":[7,0,5,11,0,0], "tab2_local_endo":[1,0,2,5,0,0],
                 "tab2_local_other":[6,0,3,6,0,0]}
    }
    for row in rows.values():
        assert sum(row["tab1_local"])==local
        assert sum(row["tab2_local_endo"])==8 and sum(row["tab2_local_other"])==15
        row["tab2_local_sum"] = vector_sum(row["tab2_local_endo"],row["tab2_local_other"])
        row["minimum_reclassifications_for_same_persons"] = category_shift_lower(row["tab1_local"],row["tab2_local_sum"])
    q = rows["CA125"]
    q["tab1_external"] = [3,4,12]
    q["tab1_combined_as_printed"] = [20,8,14]
    q["sum_of_tab1_subcohorts"] = vector_sum(q["tab1_local"],q["tab1_external"])
    q["sum_of_tab2_local_plus_tab1_external"] = vector_sum(q["tab2_local_sum"],q["tab1_external"])
    assert sum(q["tab1_external"])==external
    assert q["sum_of_tab2_local_plus_tab1_external"]==q["tab1_combined_as_printed"]
    assert q["sum_of_tab1_subcohorts"]!=q["tab1_combined_as_printed"]
    assert rows["CEA"]["minimum_reclassifications_for_same_persons"]==4
    assert rows["FIGO"]["minimum_reclassifications_for_same_persons"]==0
    assert rows["CA19-9"]["minimum_reclassifications_for_same_persons"]==0
    tab1_endo_disease = [6,3]
    tab1_endo_types = [5,1,1,2]
    assert sum(tab1_endo_disease) == sum(tab1_endo_types) == 9
    assert 9+23==32 and 17+15==32
    return {"marker_vector_order": ["normal","elevated","missing"],
            "FIGO_vector_order": ["IA","IB","IC1","IC2","IC3","II-IV"],
            "local":local, "external":external, "combined":local+external, "rows":rows,
            "followup_months_median_min_max":{
                "Li_combined":[68,1,231], "Li_local":[72,1,137],
                "Li_external":[58.5,6,231], "Ricotta_abstract":[76,6,231]},
            "recurrence_order":["event","event_free","missing"],
            "Li_tab1_recurrence":{"local":[0,23,0],"external":[0,16,3],"combined":[0,39,3]},
            "demography_controls":{"FIGO_I_Li_combined":42, "FIGO_I_Ricotta":19,
              "endo_Li_8_of_23_vs_Ricotta_1_of_19":table2(8,15,1,18)},
            "mortality_counts_open_text":{
                "Li_abstract_combined_reported":0, "Ricotta_abstract_intercurrent":2,
                "Ricotta_abstract_recurrences":0},
            "hysterectomy_group_endometrial_disease":{
                "Li_abstract_numerator":10, "Li_table1_numerator":9, "Li_denominator":32,
                "Li_abstract_fraction_pct":31.25, "Li_table1_fraction_pct":28.125,
                "Li_table1_counts_local_external":tab1_endo_disease,
                "Li_table1_counts_by_type":tab1_endo_types,
                "external_intimal_data_missing_in_table_footnote":4},
            "surgery_counts_reported":{"Li_local_fertility_sparing_radical":[6,17],
              "Li_external_fertility_sparing_radical":[4,15],
              "Ricotta_conservative_BSO_unknown":[4,14,1]}}

def partial_loglik(labels,beta):
    return sum(beta*y-log(sum(exp(beta*z) for z in labels[i:])) for i,y in enumerate(labels))

def zhao_toy():
    # Six invented events and the same hypothetical second time origin, not records.
    recurrence=[4,5,7,10,13,20]
    chemo_end=3
    r=[int(t-chemo_end<6) for t in recurrence]
    preassigned=[1,0,1,0,1,0]
    betas=[0,2,4,8,16]
    r_ll=[partial_loglik(r,beta) for beta in betas]
    independently_assigned_ll=[partial_loglik(preassigned,beta) for beta in betas]
    assert r==[1,1,1,0,0,0] and all(y>x for x,y in zip(r_ll,r_ll[1:]))
    assert independently_assigned_ll[-1] < independently_assigned_ll[0]
    return {"pure_occc":{"assessed":135,"mixed_excluded":10,"analysis":125,"endo":55,"other":70,
            "histological_continuity_inside_endo":48,"other_inside_endo":7},
            "published_pfs_hr_ci":[101.60,29.45,350.49],
            "published_pfs_hr_ci_log_midpoint":round(sqrt(29.45*350.49),10),
            "fig3_unadjusted_EM_vs_NEM_logrank":{"OS":0.013,"PFS":0.001},
            "synthetic_cox_demonstration":{"hypothetical_end_month":chemo_end,
              "invented_recurrence_months":recurrence, "betas":betas,
              "endpoint_derived_labels":r, "fixed_independent_example_labels":preassigned,
              "endpoint_derived_partial_loglik":[round(v,10) for v in r_ll],
              "fixed_independent_example_partial_loglik":[round(v,10) for v in independently_assigned_ll],
              "endpoint_derived_limit":round(-log(36),10)}}

def he():
    total = [130,71,41]
    assert sum(total)==275-30-3==242
    lymph = [13,2,8]
    early = [88,65,31]
    evald = [109,67,40]
    primary = table2(2,69,13,117)
    stage_control = table2(65,6,31,10)
    assert round(stage_control["yates_p"],3)==0.041
    assert all(primary[k]>0.05 for k in ["pearson_p","yates_p","fisher_two_sided_p"])
    return {"group_order":["Without","Arising","Coexisting"],
            "group_counts":total,"positive_lymph_nodes":lymph,"early_stage_counts":early,
            "lymphadenectomy_counts":[109,67,40],
            "lymph_arising_vs_without_as_printed_p":0.011,
            "lymph_arising_vs_coexisting_as_printed_p":0.010,
            "lymph_arising_vs_without_all_patients":primary,
            "lymph_arising_vs_coexisting_all_patients":table2(2,69,8,33),
            "lymph_all_3_groups":global_chi_3x2([[l,n-l] for n,l in zip(total,lymph)]),
            "lymph_sensitivity_assuming_all_positives_were_in_lymphadenectomy_subset":{
                "arising_vs_without":table2(2,evald[1]-2,13,evald[0]-13),
                "arising_vs_coexisting":table2(2,evald[1]-2,8,evald[2]-8)},
            "early_stage_arising_vs_coexisting_control":stage_control,
            "early_stage_arising_vs_coexisting_as_printed_p":0.041,
            "fig3_text_vs_caption":{"results":{"A":"PFS","B":"OS"},
              "caption":{"A":"OS","B":"PFS"},
              "five_year_rates_in_percent":{"PFS":[50.5,85.3,91.8],"OS":[62.6,92.4,83.9]},
              "caption_global_p":{"PFS":0.0002,"OS":0.0102}},
            "recurrence_counts":[36,6,3],"death_counts":[30,4,5],
            "later_platinum_status_in_reported_univariate_PFS_p":0.017}

def main():
    assert 51+40==77+6+8==91
    results={"Li_and_Ricotta":ccbot(),"Zhao":zhao_toy(),"He":he(),
             "Liu_clinical_vs_final_pathology_control":{
                 "source_total":160,"initial_clinical_stage_I":91,
                 "post_staging_I_II_III":[77,6,8], "surgery_groups":[51,40]}}
    print(json.dumps(results,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False))

if __name__ == "__main__":
    main()
