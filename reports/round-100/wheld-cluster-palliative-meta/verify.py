#!/usr/bin/env python3
"""Reconstruct the public printed aggregates; no packages or participant records."""
import json
from math import erfc, sqrt
from pathlib import Path

x = json.loads(Path(__file__).with_name("inputs.json").read_text())
q, w = x["qiao"], x["wheld"]
Z = 1.959963984540054

def r(x, k=9):
    return round(x, k)

def pool(rows, random):
    effects = [t - c for _, t, _, _, c, _, _ in rows]
    vars_ = [a*a/n + b*b/m for _, _, a, n, _, b, m in rows]
    fixed = [1 / v for v in vars_]
    den = sum(fixed)
    mu_f = sum(a*b for a,b in zip(fixed,effects)) / den
    Q = sum(a*(b-mu_f)**2 for a,b in zip(fixed,effects))
    df = len(rows)-1
    denom = den - sum(a*a for a in fixed)/den
    tau = max(0, (Q-df)/denom) if random else 0
    weights = [1/(v+tau) for v in vars_]
    mu = sum(a*b for a,b in zip(weights,effects)) / sum(weights)
    se = sqrt(1/sum(weights))
    return {"MD_CI": [r(mu),r(mu-Z*se),r(mu+Z*se)],
            "P_normal": float(f"{erfc(abs(mu/se)/sqrt(2)):.12g}"),
            "Q": r(Q), "I2_percent": r(100*max(0,(Q-df)/Q)) if Q else 0,
            "tau_squared": r(tau),
            "arm_totals": [sum(row[i] for row in rows) for i in [3,6]],
            "weights_percent": {row[0]: r(100*wi/sum(weights)) for row,wi in zip(rows,weights)},
            "unadjusted_individual_arm_difference": {
                 row[0]: [r(a), r(a-Z*sqrt(v)), r(a+Z*sqrt(v))]
                 for row,a,v in zip(rows,effects,vars_)}}

def sd_bound(mean, places, n, lo, hi):
    h = 0.5 * 10**(-places)
    left, right = max(lo,mean-h), min(hi,mean+h)
    assert left <= right
    m = max(left, min(right,(lo+hi)/2))
    return sqrt(n/(n-1)*(m-lo)*(hi-m))

def interval(s):
    p = len(s.split(".")[1])
    v = float(s)
    h = 0.5 * 10**(-p)
    return v-h, v+h

def impute_wald(cell):
    lo,hi = sorted(map(abs,interval(cell[0])))
    slo,shi = interval(cell[1])
    zlo,zhi = interval(cell[2])
    qlo,qhi = lo/shi, hi/slo
    return {"coef_over_SE_range":[r(qlo),r(qhi)],
            "printed_Z_range":[r(zlo),r(zhi)],"intersects":qlo<=zhi and zlo<=qhi}

primary = {key:pool(rows,key!="PAINAD") for key,rows in q["forests"].items()}
sensitivity = {key:pool([row for row in q["forests"][key] if row[0]!=ex],False)
               for key,ex in q["excluded_sensitivity_rows"].items()}
native_rounding_residuals = {
    key:[r(a-b,4) for a,b in zip(v["MD_CI"],q["printed_primary_effect_ci_p"][key])]
    for key,v in primary.items()}
sensitivity_rounding_residuals = {
    key:[r(a-b,4) for a,b in zip(v["MD_CI"],q["printed_sensitivity_effect_ci"][key])]
    for key,v in sensitivity.items()}
arm_total = [sum(k[i] for k in q["table1_treatment_control"].values()) for i in range(2)]
cadre = {}
for key,source in x["cadres"]["adjusted_lsmean_se_post_treatment_control"].items():
    row = next(row for row in q["forests"][key] if row[0]=="CADRES_PCC")
    cadre[key] = []
    for i,(m,se) in enumerate(source):
        m_print,s,n = row[1+3*i:4+3*i]
        assert m == m_print
        assert n == x["cadres"]["postintervention_dcm_pcc_ta"][i+1]
        limit = sd_bound(m,1,n,*x["standard_scores"][key])
        s_low = s - (0.05 if s in (86.3,) else 0.005)
        cadre[key].append(dict(arm=["PCC","usual_care"][i], source_adjusted_SE=se,
             adjusted_SE_times_sqrt_n=r(se*sqrt(n)), printed_forest_SD=s, printed_SD_low=r(s_low),
             back_calculated_SE=r(s/sqrt(n)), maximum_raw_sample_SD=r(limit), exceeds= s_low>limit))
namaste = []
row = next(row for row in q["forests"]["QUALID"] if row[0]=="namaste_family")
for i,(mean,se,n) in enumerate(x["namaste_family"]["mean_SE_n_after_12_month_treatment_control"]):
    m_print,s,n_print = row[1+3*i:4+3*i]
    assert mean == m_print and n == n_print
    limit = sd_bound(mean,1 if i==0 else 2,n,*x["standard_scores"]["QUALID"])
    namaste.append(dict(arm=["Namaste","usual_care"][i], source_imputation_SE=se,
          SE_times_sqrt_n=r(se*sqrt(n)), printed_forest_SD=s, back_calculated_SE=r(s/sqrt(n)),
          maximum_raw_sample_SD=r(limit), exceeds=s-0.005>limit))
assert namaste[0]["exceeds"] and not namaste[1]["exceeds"]
assert all(round(v["SE_times_sqrt_n"],2)==v["printed_forest_SD"] for v in namaste)
qualid_weights = primary["QUALID"]["weights_percent"]
relabelled_qualid_rows_weight = r(qualid_weights["CADRES_PCC"]+qualid_weights["namaste_family"])
pain_bounds = {}
for row,places in [(q["forests"]["PAINAD"][0],[2,2]),(q["forests"]["PAINAD"][2],[1,0])]:
    pain_bounds[row[0]] = []
    for i in range(2):
        m,s,n = row[1+3*i:4+3*i]
        limit = sd_bound(m,places[i],n,0,10)
        s_low = s - (0.005 if s==7.25 else 0.05)
        pain_bounds[row[0]].append(dict(n=n, printed_m=m, printed_SD=s, maximum_raw_sample_SD=r(limit),
               conservative_printed_SD_low=r(s_low), exceeds=s_low>limit))
wheld_denom = {}
for when in ("baseline","completers"):
    total = sum(data[0] for data in w[when].values())
    total_drug = sum(data[1] for data in w[when].values())
    wheld_denom[when] = {"pooled_n":total,"pooled_drug_percent":r(100*total_drug/total),"arms":{}}
    for arm,(n,d,dp,m,mp) in w[when].items():
        wheld_denom[when]["arms"][arm] = {
          "printed":dp,"drug_count":d,"arm_n":n,"drug_count_divided_by_pooled_n":r(100*d/total),
          "drug_count_divided_by_arm_n":r(100*d/n),"male_count_divided_by_arm_n":r(100*m/n),
          "male_percent_printed":mp,"matches_drug_pooled":round(100*d/total,1)==dp,
          "matches_drug_within_arm":round(100*d/n,1)==dp,"matches_sex_within_arm":round(100*m/n,1)==mp}
wheld_sqrt = [r(se*sqrt(n)) for _,se,n in w["nine_month_CMAI_treatment_control_mean_sem_n"]]
impute = {label:impute_wald(row) for label,row in w["imputation_mean_sem_z_p_printed"].items()}
marque_rows = [row.copy() for row in q["forests"]["CMAI"]]
assert marque_rows[1][0] == "MARQUE"
marque_rows[1][5] = x["marque"]["eight_month_treatment_control_mean_sd_n"][1][1]
marque_change_only = pool(marque_rows,True)
marque_row_iv_ci = marque_change_only["unadjusted_individual_arm_difference"]["MARQUE"]

assert arm_total == [952,960] and primary["QUALID"]["arm_totals"] == [271,248]
assert all(c[0]["exceeds"] and not c[1]["exceeds"] for c in cadre.values())
assert all(c["exceeds"] for c in pain_bounds["Dennis_2007"])
assert all(not c["exceeds"] for c in pain_bounds["Ying_2019"])
assert abs(cadre["CMAI"][0]["back_calculated_SE"]-9.2)<0.01
assert all(not a["intersects"] for a in impute.values())
assert all(a["matches_drug_pooled"] and not a["matches_drug_within_arm"] and a["matches_sex_within_arm"]
           for g in wheld_denom.values() for a in g["arms"].values())
assert q["bibliography_9_and_11"]["9"] == q["bibliography_9_and_11"]["11"]
assert sum(x["pilot"]["tian_table1 arms"]) == x["pilot"]["enrolled"]
assert r(w["nine_month_arm_change_treatment_control"][0]-w["nine_month_arm_change_treatment_control"][1],2) == -4.27
assert all(abs(a)<0.02 for p in (native_rounding_residuals,sensitivity_rounding_residuals) for d in p.values() for a in d)
out = {"figure_native_primary":primary,"figure_native_sensitivity":sensitivity,
       "primary_effect_residual_from_printed":native_rounding_residuals,
       "sensitivity_effect_residual_from_printed":sensitivity_rounding_residuals,
       "table1_arm_totals":arm_total,"table1_grand_total":sum(arm_total),
       "figure6_grand_total":sum(primary["QUALID"]["arm_totals"]),
       "qiao_table1_control_gap_WHELD":w["baseline"]["TAU"][0]-q["table1_treatment_control"]["WHELD_main"][1],
       "cadres_SE_vs_SD":cadre,"namaste_imputation_SE_vs_SD":namaste,
       "QUALID_CADRES_plus_Namaste_printed_IV_weight_percent":relabelled_qualid_rows_weight,
       "PAINAD_raw_SD_bounds":pain_bounds,
       "wheld_percentages":wheld_denom,"wheld_descriptive_SE_times_sqrt_n":wheld_sqrt,
       "wheld_imputation_Wald":impute,"marque_control_followup_SD_corrected_only_under_printed_IV":{
           "row":marque_row_iv_ci,"pooled":marque_change_only["MD_CI"]}}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
