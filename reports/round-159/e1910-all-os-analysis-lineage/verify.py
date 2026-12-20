"""Offline checks on E1910 published aggregate estimates."""
import json
import sys
from decimal import Decimal as D
from pathlib import Path


def main(d):
    p = d["adult_population"]
    neg = p["randomized_mrd_negative"]
    positive = p["all_mrd_positive_by_assigned_arm"]
    assign = p["mrd_pos_later_assigned_to_combination"]
    early_pos = p["mrd_pos_early_randomized_total"]
    step3 = p["all_step3_by_assigned_arm"]
    assert sum(neg) == 224 and sum(positive) == early_pos + assign == 62
    assert positive[0]-assign == positive[1] == 22
    assert [a+b for a,b in zip(neg,positive)] == step3
    assert sum(step3) == p["all_step3_total"] == p["pbac_step3_reported_randomized"] == 286
    assert sum(neg)+early_pos == p["verified_total_randomized"] == 268
    assert 268+assign == 286
    print(f"Step 3: {sum(neg)} MRD-negative randomized + {early_pos} MRD-positive initially randomized + {assign} later assigned.")
    print(f"MRD-positive assignment groups {positive}; overall {step3}; randomization total {p['verified_total_randomized']}.")

    sets = d["followup"]
    a,b,all_stage = (sets[k] for k in ("pbac_adult_FAS","cda_FAS","cda_all_step3"))
    assert a["cutoff"] == b["cutoff"] == all_stage["cutoff"] == "2023-06-23"
    assert a["n"] == b["n"] == neg and all_stage["n"] == step3
    assert a["os_year_7"] == b["os_year_7"] and a["os_year_5"] == sets["fda_adult"]["os_year_5"]
    assert a["os_year_7"] != all_stage["os_year_7"] and a["rfs_year_7"] != a["os_year_7"]
    assert sets["fda_pediatric_other_trial"]["study"] != d["study"]
    print(f"Adult FAS 7-year OS {a['os_year_7']}; overall Step 3 7-year OS {all_stage['os_year_7']}; adult FAS 7-year RFS {a['rfs_year_7']}.")

    v,w = [d["abstract_versions"][s] for s in ("eha_mrd_negative_rfs","sponsor_mrd_negative_rfs")]
    assert (v["n"],v["hr"],v["p"],v["ci"][1]) == (w["n"],w["hr"],w["p"],w["ci"][1])
    hr = D(v["hr"])
    low,up = [D(x) for x in v["ci"]]
    center_upper = ((low+D("0.0005"))*(up+D("0.005"))).sqrt()
    assert center_upper < hr-D("0.005")
    implied = hr*hr/up
    lo_possible = (hr-D("0.005"))**2/(up+D("0.005"))
    hi_possible = (hr+D("0.005"))**2/(up-D("0.005"))
    assert lo_possible < D(w["ci"][0]) < hi_possible
    print(f"Max log-Wald center {center_upper:.9f} vs HR minimum {hr-D('0.005')}.")
    print(f"Conditional endpoint {implied:.9f}; rounding range [{lo_possible:.9f}, {hi_possible:.9f}].")
    print("OK")


if __name__ == "__main__":
    if sys.argv[1:] == ["--stdin"]:
        d = json.load(sys.stdin)
    else:
        d = json.loads(Path(__file__).with_name("evidence.json").read_text(encoding="utf-8"))
    main(d)
