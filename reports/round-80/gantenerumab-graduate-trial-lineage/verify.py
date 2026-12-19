"""Recompute study identity matches, participant ledger, and the conference-slide flow."""
import json
from decimal import Decimal as D
from pathlib import Path

root = Path(__file__).resolve().parent
x = json.loads((root / "inputs.json").read_text(encoding="utf-8"))
a, b = (x[t] for t in ("I","II"))
diff = lambda m,n: [v-w for v,w in zip(m,n)]
clinical = {}
for label, t in (("I",a),("II",b)):
    delta_from_printed = D(t["CDRSB_mean_change"][1]) - D(t["CDRSB_mean_change"][0])
    lo, hi = map(D,t["CDRSB_95CI"])
    clinical[label] = {
        "CDRSB_all_arm_means_positive": all(D(i)>0 for i in t["CDRSB_mean_change"]),
        "contrast_from_rounded_means": str(delta_from_printed),
        "reported_adjusted_contrast": t["CDRSB_contrast_active_minus_placebo"],
        "reported_CI_contains_zero": lo < 0 < hi,
        "reported_P": t["CDRSB_p"],
        "PET_contrast_CL": t["PET_contrast_active_minus_placebo_CL"],
        "randomized_minus_assigned_and_dosed": diff(t["global_randomized"],t["global_assigned_and_dosed"]),
        "analysis_n": sum(t["CDRSB_analysis_n"]),
    }
ids = {
    "independent_US_nct_equal": a["clinicaltrials_nct"] == b["clinicaltrials_nct"],
    "EU_NCT_equal": a["eudract_result_nct"] == b["eudract_result_nct"],
    "protocol_covers_agree_with_US": all(t["clinicaltrials_nct"]==t["protocol_cover_nct"] for t in (a,b)),
    "protocol_II_acceptance_agrees_with_EU_II_NCT_field": b["protocol_acceptance_form_nct"]==b["eudract_result_nct"]
}
assert ids == {"independent_US_nct_equal": False,"EU_NCT_equal": True,
               "protocol_covers_agree_with_US": True,"protocol_II_acceptance_agrees_with_EU_II_NCT_field": True}
china = {
    "extension_randomized": sum(a["china_extension_randomized"]),
    "extension_safety": sum(a["china_extension_safety"]),
    "extension_116w_CDRSB_available": sum(a["china_extension_CDRSB_n"]),
    "EU_China_geographic_enrollment": a["eudract_country_china_n"],
    "geographic_minus_extension_size": a["eudract_country_china_n"]-sum(a["china_extension_randomized"]),
    "I_global_randomized_plus_extension": sum(a["global_randomized"])+sum(a["china_extension_randomized"]),
    "I_global_dosed_plus_extension_safety": sum(a["global_assigned_and_dosed"])+sum(a["china_extension_safety"]),
    "II_global_randomized": sum(b["global_randomized"]),
    "II_global_dosed": sum(b["global_assigned_and_dosed"]),
    "II_registry_labeled_randomized_n": sum(b["registry_labeled_randomized"]),
    "II_safety_vs_dosed_by_assignment": diff(b["safety_by_treatment_received"],b["global_assigned_and_dosed"]),
    "II_dosed_vs_CDRSB_analysis": diff(b["global_assigned_and_dosed"],b["CDRSB_analysis_n"])
}
assert china["I_global_randomized_plus_extension"]==a["US_actual_enrollment"]
assert china["I_global_dosed_plus_extension_safety"]==a["eudract_worldwide_n"]
assert china["II_global_dosed"]==b["eudract_worldwide_n"]==b["US_actual_enrollment"]==china["II_registry_labeled_randomized_n"]
assert china["II_global_randomized"]-china["II_global_dosed"]==5
assert china["II_safety_vs_dosed_by_assignment"]==[-3,3]
assert clinical["I"]["randomized_minus_assigned_and_dosed"]==[1,0]
assert clinical["II"]["randomized_minus_assigned_and_dosed"]==[5,0]
s = x["older_OLE_conference_slide_10"]
n = s["screen_start"]
flow = {"start": n}
for name, exclusions in s["exclusions_by_row"]:
    n = diff(n,exclusions)
    assert min(n)>=0
    flow[name]=n
assert n==s["retained"]==s["domestic_section_4_1_retained"]
p = x["older_PET_reference_49"]
before, after = map(sum,(p["at_least_one_follow_up_scan"],p["month_36_scan"]))
assert before == 67 and after == 30
out = {
    "identifiers":ids, "participant_flow":china, "clinical_and_PET":clinical,
    "older_external_OLE_filter_ledger":flow,
    "reference_49_PET": {
        "one_plus_follow_up_scans":before,"month_36_scans":after,
        "month_36_amyloid_negative_fraction":str(D(p["amyloid_negative_at_month_36"])/D(after)),
        "month_36_share_of_any_follow_up_PET_pct":str((100*D(after)/D(before)).quantize(D(".01")))
    }
}
print(json.dumps(out,ensure_ascii=False,indent=2))
