#!/usr/bin/env python3
"""Recompute published aggregate field checks. Python standard library only."""
import json
import math
from pathlib import Path

d=json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
cn=d["kunming"]; w=d["eortc26101"]; f=d["fda"]
q=1.959963984540054

def cox(row):
    b,se=row["beta"],row["se"]
    zl,zu=sorted((abs(b+.0005),abs(b-.0005)))
    p=lambda z:math.erfc(z/math.sqrt(2))
    return {
        "HR":math.exp(b),"ordinary_95_Wald_CI":[math.exp(b-q*se),math.exp(b+q*se)],
        "ordinary_two_sided_Wald_P":p(abs(b)/se),
        "P_closure_with_printed_three_decimal_beta_and_SE":[p(zu/(se-.0005)),p(zl/(se+.0005))],
        "printed_P_three_decimal_interval":[row["p"]-.0005,row["p"]+.0005],
    }

def stat(c,n,kind):
    a,b=c
    n0,n1=n
    N=n0+n1
    col1=a+b; col2=N-col1
    mn=min(i*j/N for i in (n0,n1) for j in (col1,col2))
    det=abs(a*n1-b*n0)
    if kind=="yates":
        det=max(0,det-N/2)
    ch=N*det**2/(n0*n1*col1*col2)
    return {"min_expected":mn,"chi2":ch,"P_df1":math.erfc(math.sqrt(ch/2))}

sel={}
for field,row in cn["table2_5_6_positive_controls"].items():
    a=stat(row["observed"],cn["group_n"],"pearson")
    y=stat(row["observed"],cn["group_n"],"yates")
    m="pearson" if a["min_expected"]>=5 else "yates"
    v=(a if m=="pearson" else y)
    sel[field]={"closest_by_expected_count_rule":m,"pearson":a,"yates":y,
        "both_fields_match_at_three_decimals":round(v["chi2"],3)==row["chi2"] and round(v["P_df1"],3)==row["p"]}

rows={r["label"]:cox(r) for r in cn["table4"]}
stratum=cn["table3"]
lab=d["labeled_china"]
phase=d["phase_related"]

out={
    "kunming_single_variable":{
       "age_P_in_valid_probability_range":0<=stratum["age"]["p_field"]<=1,
       "admission_score_HR_in_reported_interval":
            stratum["admission_score"]["ci95"][0]<=stratum["admission_score"]["hr"]<=stratum["admission_score"]["ci95"][1],
       "admission_score_reported_HR_equals_reported_P":stratum["admission_score"]["hr"]==stratum["admission_score"]["p_field"],
       "admission_score_log_CI_center_if_symmetrical":math.sqrt(math.prod(stratum["admission_score"]["ci95"])),
    },
    "kunming_multivariable_standard_Wald":rows,
    "kunming_selected_categorical_controls":sel,
    "eortc26101_populations":{
      "original_randomized_total":sum(w["randomized"]),"regulatory_ITT_total":sum(f["regulatory_itt"]),
      "arm_count_difference_original_minus_regulatory": [a-b for a,b in zip(w["randomized"],f["regulatory_itt"])],
      "fda_table7_treated_PP_total":sum(f["table7_pp"]),"fda_table8_treated_total":sum(f["table8_treated"]),
      "fda_table8_minus_table7_by_arm":[a-b for a,b in zip(f["table8_treated"],f["table7_pp"])],
      "fda_table8_total_minus_table7_total":sum(f["table8_treated"])-sum(f["table7_pp"]),
      "fda_table8_reconstruction":[a-b for a,b in zip(f["regulatory_itt"],f["not_treated"])],
      "original_and_regulatory_deaths":[w["overall_deaths"],sum(f["deaths"])],
      "chinese_label_agrees_with_fda_on_each_key":[lab[k]==f[m] for k,m in
          [("printed_itt","regulatory_itt"),("os_hr","os_hr"),("os_p","os_p"),
           ("pfs_hr","pfs_hr"),("pfs_ci","pfs_ci"),("pfs_median_months","pfs_median_months")]],
    },
    "independent_regorafenib_snapshot":{
       "regoma_overall_randomized":sum(phase["randomized"]),
       "GBM_AGILE_recurrent_randomized":sum(phase["agile_recurrent_randomized"]),
       "GBM_AGILE_recurrent_probability":phase["agile_recurrent_bayesian_probability"],
    },
}
r=rows["histology row 2 (ODG)"]
assert r["P_closure_with_printed_three_decimal_beta_and_SE"][1] < r["printed_P_three_decimal_interval"][0]
assert round(r["HR"],3)==.135 and [round(c,3) for c in r["ordinary_95_Wald_CI"]]==[.033,.546]
assert all(x["both_fields_match_at_three_decimals"] for x in sel.values())
e=out["eortc26101_populations"]
assert e["fda_table8_reconstruction"]==f["table8_treated"] and e["fda_table8_total_minus_table7_total"]==60
assert all(e["chinese_label_agrees_with_fda_on_each_key"])
print(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
