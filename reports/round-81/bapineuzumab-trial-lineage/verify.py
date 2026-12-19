"""Rebuild Bapineuzumab participant sets, numeric propagation, and study identity."""
from decimal import Decimal as D
import json
from pathlib import Path

root = Path(__file__).resolve().parent
s = json.loads((root / "inputs.json").read_bytes())
keys = ("302","301")
a,b = (s[k] for k in keys)
base = [sum(k["randomized_and_treated"]) for k in (a,b)]
mitt = [sum(k["mITT"]) for k in (a,b)]
zh = s["cn_literature"]
assert zh["sun_2023_carrier_noncarrier"]==zh["dxy_2014_carrier_noncarrier"]
prop = [u-v for u,v in zip(zh["sun_2023_carrier_noncarrier"],base)]
assert prop==[100,0] and mitt==zh["dxy_2014_carrier_noncarrier_mITT"]
cohorts = {}
for k,t in zip(keys,(a,b)):
    missing_initial_arms = [v-t["mITT"][i] for i,v in enumerate(t["randomized_and_treated"][:len(t["mITT"])])]
    omitted_arm_n = sum(t["randomized_and_treated"][len(t["mITT"]):])
    omitted = sum(t["randomized_and_treated"])-sum(t["mITT"])
    assert omitted == omitted_arm_n+sum(missing_initial_arms)
    cohorts[k] = {
        "randomized_and_treated":sum(t["randomized_and_treated"]),
        "mITT":sum(t["mITT"]),
        "randomized_and_treated_minus_mITT":omitted,
        "difference_in_preserved_arms":missing_initial_arms,
        "omitted_randomized_arm_n":omitted_arm_n,
        "PET":sum(t["PET"]),"CSF":sum(t["CSF"]),"vMRI":sum(t["vMRI"])
    }

clinical = {}
for k,t in s["table_2"].items():
    ds = [str(D(q)-D(t["change"][0])) for q in t["change"][1:]]
    assert ds==t["versus_placebo"]
    clinical[k]={"within_arm":t["change"],"between_arm":ds,"p":t["p"]}
assert zh["dxy_carrier_values_labeled_as_change_from_baseline"]==[clinical[z]["between_arm"][0] for z in ("302_ADAS_cog11","302_DAD")]

p = s["351_open_label"]
true_ids = {k:s[k]["nct"] for k in ("301","302")}
printed = p["printed_parent_mapping_pdf_page_2"]
transposed = all(printed[k]==true_ids[j] and printed[k]!=true_ids[k] for k,j in (("301","302"),("302","301")))
assert transposed and sum(base)==p["parent_total_figure_1"] and sum(mitt)==p["parent_mITT"]
extension_total = sum(p["extension_enrolled"])
published_final_safety = sum(p["paper_final_lock_four_safety_arms"])
published_first_lock = sum(p["paper_first_lock_four_safety_arms"])
registry_n = p["registry_actual_enrollment"]
assert published_final_safety + p["paper_prior_high_dose_noncarrier_arms"] == extension_total
assert [sum(p["paper_final_lock_four_safety_arms"][:2]), sum(p["paper_final_lock_four_safety_arms"][2:])+p["paper_prior_high_dose_noncarrier_arms"]] == p["extension_enrolled"]
assert extension_total-registry_n==566
assert published_first_lock-registry_n==416
actual_loss = base[0]-mitt[0]
implied_loss = zh["dxy_2014_carrier_noncarrier"][0]-mitt[0]
print(json.dumps({
    "cohorts":cohorts,
    "cn_reported_minus_primary":prop,
    "carrier_source_vs_DXY_gap_before_mITT_n":[actual_loss,implied_loss],
    "carrier_source_gap_pct":str((100*D(actual_loss)/D(base[0])).quantize(D(".01"))),
    "DXY_implied_carrier_gap_pct":str((100*D(implied_loss)/D(zh["dxy_2014_carrier_noncarrier"][0])).quantize(D(".01"))),
    "clinical_primary":clinical,
    "printed_351_parent_numbers_are_transposed":transposed,
    "official_parent_NCT_pairs":true_ids,
    "extension_flow":{
        "parent_randomized_and_dosed":sum(base),"parent_mITT":sum(mitt),"parent_completers":p["parent_completed"],
        "actually_entered_open_label_extension":extension_total,
        "registry_actual_enrollment":registry_n,
        "published_minus_registry":extension_total-registry_n,
        "first_lock_four_safety_arms_n":published_first_lock,
        "final_lock_four_safety_arms_n":published_final_safety,
        "additional_final_lock_safety_cohort_n":p["paper_prior_high_dose_noncarrier_arms"],
        "still_in_follow_up_at_sponsor_termination":sum(p["paper_continued_to_sponsor_termination"])
    }
},ensure_ascii=False,indent=2))
