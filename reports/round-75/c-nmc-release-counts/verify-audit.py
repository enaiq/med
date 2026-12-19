#!/usr/bin/env python3
"""C-NMC public article and release arithmetic from transcribed published values."""
from fractions import Fraction as Q
import json

TCIA = {"I":{"subjects":[47,26],"cells":[7272,3389]},
        "II":{"subjects":[13,15],"cells":[1219,648]},
        "III":{"subjects":[9,8],"cells_total":2586}}
HPAT_T1 = {"DesNet-201":"78.865", "ResNet50":"79.535",
           "VGG16":"76.889", "SE-ResNet50Xt":"76.012","EfficientNet-B3":"84.524"}
HPAT_T2 = {"row1":"68.398","row2":"70.166","row3":"80.824",
           "row4":"82.110","row5":"75.416","row6":"77.647"}

def support(p,n):
    low=(Q(p)-Q(1,2000))/100
    up=low+Q(1,100000)
    k=(n*low).__ceil__()
    return k if 0<=k<=n and Q(k,n)<up else None

def close(p,n):
    x=Q(p)/100*n
    k=(x+Q(1,2)).__floor__()
    v=Q(100*k,n)
    return {"nearest_correct":k,"nearest_percent":f"{float(v):.8f}",
            "signed_percent_point_difference_nearest_minus_printed":f"{float(v-Q(p)):.8f}",
            "correct_if_in_rounding_interval":support(p,n)}

def test_acc(rows):
    combos={n:[k for k,p in rows.items() if support(p,n) is not None]
            for n in range(1,TCIA["III"]["cells_total"]+1)}
    best=max(map(len,combos.values()))
    return {"printed_percent":rows,"phase_II_1867":{k:close(p,1867) for k,p in rows.items()},
            "phase_III_2586":{k:close(p,2586) for k,p in rows.items()},
            "max_support_at_one_n_at_most_2586":best,
            "all_max_support_denominators":{str(n):ks for n,ks in combos.items() if len(ks)==best}}

def main():
    byclass=[sum(x) for x in zip(*(a["subjects"] for a in TCIA.values()))]
    print_wt=[84,70]
    phasecells={phase:(sum(p["cells"]) if "cells" in p else p["cells_total"])
                for phase,p in TCIA.items()}
    hpat={"train":8258,"validation":2132,"test":1867}
    wt_pd={"ResNet18":("57.97","80.50"),"MobileNetV2":("53.72","85.52"),
           "InceptionV1":("78.99","91.50")}
    out={
        "release":{"phase":{"as_published":TCIA,"cell_totals":phasecells},
                   "phase_cell_total":sum(phasecells.values()),
                   "TCIA_collection_file_count":15135,
                   "collection_file_count_minus_cells":15135-sum(phasecells.values()),
                   "total_people_case_control":byclass,"total_people":sum(byclass)},
        "WT_DFN":{"sec_2_5_stated_case_control_subjects":print_wt,
                  "count_excess_by_class":[a-b for a,b in zip(print_wt,byclass)],
                  "count_excess_total":sum(print_wt)-sum(byclass),
                  "paper_specific_phase_counts_agree_with_TCIA_readme":True,
                  "sec_3_2_prose_accuracy_percent":"83.41","table_1_WF1S_percent":"83.41",
                  "table_1_WF1S_plus_minus":"0.57",
                  "table_1_WF1S_baseline_percent":"82.46",
                  "table_1_WF1S_baseline_difference_percent_points":"0.95",
                  "table_2_final_phase_III_WF1S_percent":"92.30",
                  "sec_3_4_official_comparator_named_value_percent":"92.34",
                  "table_3_local_PD_WF1S_gain_source_numbers":wt_pd,
                  "table_3_local_PD_WF1S_gains_pp":{k:f"{float(Q(b)-Q(a)):.2f}"
                                             for k,(a,b) in wt_pd.items()}},
        "HPAT":{"p2074_stated_total":12527,"p2074_subgroups":hpat,
                "p2074_subgroup_sum":sum(hpat.values()),
                "total_minus_subgroup_sum":12527-sum(hpat.values()),
                "phase_I_plus_phase_II_cell_total":phasecells["I"]+phasecells["II"],
                "published_training_plus_validation":hpat["train"]+hpat["validation"],
                "phase_I_minus_published_training_and_validation":
                    phasecells["I"]-hpat["train"]-hpat["validation"],
                "table_1":test_acc(HPAT_T1),"table_2":test_acc(HPAT_T2)}
    }
    assert byclass==[69,49]
    assert out["HPAT"]["table_1"]["max_support_at_one_n_at_most_2586"]==2
    assert out["HPAT"]["table_2"]["max_support_at_one_n_at_most_2586"]==4
    print(json.dumps(out,sort_keys=True,indent=2))

if __name__=="__main__":
    main()
