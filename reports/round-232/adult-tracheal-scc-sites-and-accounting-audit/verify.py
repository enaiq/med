#!/usr/bin/env python3
"""R232 aggregates: arithmetic and ordinary 2×3 Pearson tail (two degrees of freedom)."""
import json
from math import exp

def pearson_two_by_three(a,b):
    r = [sum(a),sum(b)]
    n = sum(r)
    c = [i+j for i,j in zip(a,b)]
    stat = sum((obs - rk*ck/n)**2/(rk*ck/n)
               for row, rk in zip([a,b],r) for obs, ck in zip(row,c))
    return {"chi_squared":round(stat,10),"df":2,"p":round(exp(-stat/2),10)}

scc_n = 20
scc_site = [3,2,14]
scc_site_printed_percent = [15,10,70]
published_site_p = 0.044
# Mixed-age ACC appears solely as the comparison columns of the published test.
acc_site_paper_numbers = [6,1,3]
stat = pearson_two_by_three(scc_site,acc_site_paper_numbers)
hyp = []
for idx, site in enumerate(["upper","middle","lower"]):
    row = [n+(k==idx) for k,n in enumerate(scc_site)]
    hyp.append({"extra_SCC_entry_assigned_to":site,"hypothetical_SCC_counts":row,
                **pearson_two_by_three(row,acc_site_paper_numbers)})
assert (sum(scc_site),scc_n-sum(scc_site)) == (19,1)
assert [100*k/scc_n for k in scc_site] == scc_site_printed_percent
assert round(stat["p"],3) == published_site_p

ncc_hist = [78,24,26]
ncc_rows = {"comorbidity_yes":{"all":6,"strata":[11,8,6]},
            "personal_cancer_history_yes":{"all":6,"strata":[1,4,1]},
            "node_negative":{"all":75,"strata":[45,14,16]},
            "node_positive":{"all":10,"strata":[4,5,1]},
            "node_unknown_Nx":{"all":42,"strata":[29,5,9]}}
for v in ncc_rows.values():
    v["strata_total"] = sum(v["strata"])
    v["strata_minus_all"] = v["strata_total"]-v["all"]
assert sum(ncc_hist) == 128
assert ncc_rows["comorbidity_yes"]["strata_total"] == 25
assert ncc_rows["node_unknown_Nx"]["strata_total"] == 43
ncc_nodal_all = sum(ncc_rows[k]["all"] for k in ("node_negative","node_positive","node_unknown_Nx"))
ncc_nodal_st = sum(ncc_rows[k]["strata_total"] for k in ("node_negative","node_positive","node_unknown_Nx"))
assert (ncc_nodal_all,ncc_nodal_st) == (127,128)

out = {
    "Xiangya_adult_primary_tracheal_SCC":{
        "doi":"10.21037/tcr.2019.11.55","n":20,"age_range_years":[32,74],
        "site_labels":["upper","middle","lower"],
        "SCC_site_counts_as_printed":scc_site,"SCC_site_percent_as_printed":scc_site_printed_percent,
        "SCC_site_three_row_count":sum(scc_site),"difference_to_adult_SCC_n":scc_n-sum(scc_site),
        "comparison_counts_ACC_as_printed_mixed_age":acc_site_paper_numbers,
        "printed_site_p":published_site_p,"pearson_on_printed_cell_counts":stat,
        "hypothetical_one_extra_entry":hyp,
        "distinct_printed_P_roles":{"whole_curve":0.104,"year_3_as_labelled":0.377,"year_5_as_labelled":0.243}
    },
    "NCC_publication_table_controls":{
        "doi":"10.21037/tlcr-22-258","only_publication_accounting_no_age_specific_rates":True,
        "printed_all_n":128,"histology_column_sizes":ncc_hist,"rows":ncc_rows,
        "nodal_rows_all_column_total":ncc_nodal_all,"nodal_rows_sum_of_strata_total":ncc_nodal_st
    }
}
print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))
