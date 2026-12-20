#!/usr/bin/env python3
"""Published aggregate checks; offline, standard library, no clinical records."""
from datetime import date
from fractions import Fraction as F
from math import prod
import json

# Yao 2026 Table 1: (categories/positive count, no recurrence, recurrence).
# Wang 2024 Table 1: same ordered categories, overall. The last four rows
# are reported separately because of labels (2) and discrepant totals (2).
FREQUENCIES = {
    "sex_M_F": ((840, 364), (65, 20), (905, 384)),
    "side_L_R": ((596, 608), (40, 45), (636, 653)),
    "smoking_yes": ((457,), (34,), (491,)),
    "flank_or_abdominal_pain_yes": ((257,), (30,), (287,)),
    "hematuria_yes": ((128,), (18,), (146,)),
    "palpable_mass_yes": ((3,), (1,), (4,)),
    "cT_1a_1b_2a_2b": ((615, 458, 111, 20), (21, 27, 26, 11), (636, 485, 137, 31)),
    "RENAL_4to6_7to9_10to12": ((537, 456, 211), (17, 24, 44), (554, 480, 255)),
    "approach_open_lap_robot": ((37, 1049, 118), (14, 64, 7), (51, 1113, 125)),
    "surgery_partial_radical": ((756, 448), (30, 55), (786, 503)),
    "margin_positive_negative": ((17, 1187), (3, 82), (20, 1269)),
    "necrosis_yes": ((170,), (25,), (195,)),
    "sarcomatoid_yes_no": ((8, 1196), (2, 83), (10, 1279)),
    "pT_1a_1b_2a_2b_3a_vs_3": ((605, 408, 86, 16, 89), (20, 21, 14, 5, 25), (625, 429, 100, 21, 114)),
    "grade_low_high_WHO_ISUP_vs_Fuhrman": ((947, 257), (38, 47), (985, 304)),
    "hypertension_yes": ((762,), (52,), (600,)),
    "diabetes_yes": ((320,), (25,), (255,)),
}
GRAY = ["pT_1a_1b_2a_2b_3a_vs_3", "grade_low_high_WHO_ISUP_vs_Fuhrman"]
DIFFER = ["hypertension_yes", "diabetes_yes"]
GRADES = {"no_recurrence": (388,559,232,25), "recurrence": (13,25,36,11)}
PLOT_TIMES_MONTHS = (0,14,28,43,57,71)
J_AT_RISK = {"low": (203,187,121,64,22,2), "high": (185,163,102,58,23,0)}
K_CUM_EVENTS = {"low": (0,1,5,5,5,5), "high": (0,7,18,20,21,21)}
ABSTRACT_KM = {"low": "0.923", "high": "0.745"}
# Aggregate raster geometry from official print p448, Figure 3J.
# Units: pixel coordinates, zero-based from upper left, of embedded 1772x985 figure.
# The 60-month vertical lies inside the stable tested strip x 1333–1390.
Y_100_BAND = (94,98)
Y_0_BAND = (912,915)
J_COLOR_Y = {"low": (118,125), "high": (221,228)}
MODELS = ("CoxPH","Ridge Cox","Elastic-net Cox","Weibull AFT","RSF","GBSA","CGBSA")
C_INDEX_TEST = ("0.770","0.769","0.769","0.772","0.760","0.773","0.767")
AUC_TEST = {
    "12": ("0.879","0.881","0.878","0.885","0.889","0.849","0.852"),
    "36": ("0.777","0.771","0.770","0.774","0.757","0.784","0.777"),
    "60": ("0.811","0.802","0.804","0.804","0.792","0.806","0.794"),
}

def km_bounds(risk, cumulative):
    # At each time in (t[i-1],t[i]] the number at risk is at least R[i].
    # Product(1 - d/r) >= 1 - sum(d)/R[i], also allowing ties at t[i].
    # Upper bound: put all the interval's events before censoring.
    deltas = [b-a for a,b in zip(cumulative,cumulative[1:])]
    lowers = [F(max(0,b-d),b) if b and d else F(int(not d))
              for a,b,d in zip(risk,risk[1:],deltas)]
    uppers = [F(a-d,a) if d else F(1) for a,d in zip(risk,deltas)]
    return (prod(lowers), prod(uppers)), deltas

def y_envelope(ys):
    out = [F(y0-y,y0-y100)
           for y0 in Y_0_BAND for y100 in Y_100_BAND for y in ys]
    return min(out), max(out)

def percent_interval(interval):
    return [round(float(x*100),6) for x in interval]

def main():
    totals = {}
    for key,(yno,yyes,w) in FREQUENCIES.items():
        y = tuple(a+b for a,b in zip(yno,yyes))
        totals[key]={"yao_2026_by_outcome": [yno,yyes], "yao_2026_overall": y,
                     "wang_2024_overall": w, "exact_match": y==w}
    exact=[key for key,item in totals.items() if item["exact_match"] and key not in GRAY]
    same=[key for key in GRAY if totals[key]["exact_match"]]
    assert len(exact)==13 and len(same)==2
    assert all(not totals[key]["exact_match"] for key in DIFFER)
    grade_bins={key:(sum(ls[:2]),sum(ls[2:])) for key,ls in GRADES.items()}
    assert list(grade_bins.values()) == list(FREQUENCIES[GRAY[1]][:2])
    j_total=sum(r[0] for r in J_AT_RISK.values())
    k_total=sum(r[-1] for r in K_CUM_EVENTS.values())
    km={}
    for key in J_AT_RISK:
        assert K_CUM_EVENTS[key][-1] == K_CUM_EVENTS[key][-2]
        bounds, deltas = km_bounds(J_AT_RISK[key], K_CUM_EVENTS[key])
        strip=y_envelope(J_COLOR_Y[key])
        # Abstract printed one decimal percent; entire rounding neighborhood is below bounds.
        assert F(ABSTRACT_KM[key])+F(1,2000)<min(bounds[0],strip[0])
        assert strip[0]<=bounds[1] and strip[1]>=bounds[0]
        km[key]={"figure_3J_risk_counts": J_AT_RISK[key],
                 "figure_3K_cumulative_events": K_CUM_EVENTS[key],
                 "increments": deltas,
                 "abstract_60_month_percent": float(F(ABSTRACT_KM[key])*100),
                 "figure_3J_digitized_percent_band": percent_interval(strip),
                 "conditional_KM_percent_interval": percent_interval(bounds),
                 "conditional_KM_fraction_interval": [str(v) for v in bounds]}
    assert j_total==388 and k_total==26
    models={}
    for name,ci in zip(MODELS,C_INDEX_TEST):
        i=MODELS.index(name)
        models[name]={"c_index_test":ci,"auc_test":{t:v[i] for t,v in AUC_TEST.items()}}
    g_rank={t:1+sum(F(x)>F(v[5]) for x in v) for t,v in AUC_TEST.items()}
    assert g_rank=={"12":7,"36":1,"60":2}
    g_diff_abs=F("0.773")-F("0.762")
    g_diff_fig=F("0.773")-F(models["CoxPH"]["c_index_test"])
    old_cox={
        "fuhrman_grade_III_IV": {"positive_n":88,"univariate_hr_ci":["5.993","2.720","13.207"],"univariate_factor_p":"<0.001",
                                "multivariate":["5.290","2.106","13.286"]},
        "pT3": {"positive_n":36,"univariate_hr_ci":["5.993","2.720","13.207"],"univariate_factor_p":"<0.001",
                "multivariate":["2.039","0.886","4.691"]}}
    iva,ivb=old_cox.values()
    assert iva["univariate_hr_ci"]==ivb["univariate_hr_ci"] and iva["multivariate"]!=ivb["multivariate"]
    return {
      "yao_fig3": {
          "title_panel_j":"训练集无复发生存曲线",
          "n_declared":{"train":901,"test":388},"figure_3J_total":j_total,
          "figure_3K_events_total":k_total,"full_events":85,"full_n":1289,
          "expected_test_events_under_proportional_allocation":round(j_total*85/1289,9),
          "time_ticks_months":PLOT_TIMES_MONTHS,"at_60_groups":km,
          "digitization": {"image_px":[1772,985],"checked_x_columns":[1333,1350,1370,1390],
                           "57_month_x":[1307,1308],"71_month_x":[1530,1530],
                           "60_month_x_approx":1355,
                           "100_percent_y":Y_100_BAND,"0_percent_y":Y_0_BAND,"group_y":J_COLOR_Y}},
      "yao_testing": {"fig2A_D":models,"gbsa_auc_ranks_among_7":g_rank,
                      "coxph_test_c_index_abstract":"0.762","coxph_test_c_index_figure":"0.770",
                      "gbsa_c_index_test_abstract_and_figure":"0.773",
                      "gbsa_minus_coxph_abstract":float(g_diff_abs),"gbsa_minus_coxph_figure":float(g_diff_fig)},
      "yao_ninth_input": {"bilingual_abstract_enumerated":8,"results_reported":9,
                           "WHO_ISUP_grade_1_to_4_by_event_group":GRADES,
                           "grade_1_2_vs_3_4_by_event_group":grade_bins},
      "lineage": {"scope_both":"Second Hospital of Tianjin Medical University, 2017-01 to 2020-12, cT1-2N0M0 ccRCC after nephrectomy",
                  "wang_2024_split":[902,387],"yao_2026_split":[901,388],
                  "wang_2024_followup_cutoff":"2022-12-01","yao_2026_followup_cutoff":"2023-12-31",
                  "cutoff_days_difference":(date(2023,12,31)-date(2022,12,1)).days,
                  "frequencies":totals,"exact_fields":exact,"equivalent_counts_different_label_fields":same,
                  "different_fields":DIFFER},
      "wang_table_3": {"validation_n":387,"rows":old_cox,
                       "conditional_positive_group_symmetric_difference_lower_bound":abs(iva["positive_n"]-ivb["positive_n"])},
    }

if __name__=="__main__":
    print(json.dumps(main(),ensure_ascii=False,sort_keys=True,indent=2))
