#!/usr/bin/env python3
"""Offline checks of published clinical aggregate outcomes, text roles and clocks."""
import json
from datetime import date
from math import erfc, log, sqrt
from pathlib import Path
from statistics import NormalDist

v = json.loads(Path(__file__).with_name("source-values.json").read_text(encoding="utf-8"))
Z95 = NormalDist().inv_cdf(.975)

def two_sided_normal(z):
    return erfc(abs(z) / sqrt(2))

def wald95(row):
    # Ordinary log-Wald only. Each printed input may independently round at .01.
    # Allowing endpoints independently favors compatibility.
    hr, lower, upper, p = row
    wmax = log((upper+.005)/(lower-.005))/(2*Z95)
    wmin = log((upper-.005)/(lower+.005))/(2*Z95)
    zmin, zmax = -log(hr+.005)/wmax, -log(hr-.005)/wmin
    point = log(upper/lower)/(2*Z95)
    return {"raw_printed_p":p,"nominal_two_sided_from_printed_hr_and_ci":two_sided_normal(log(hr)/point),
            "p_rounding_envelope": [two_sided_normal(zmax), two_sided_normal(zmin)]}

def main():
    mat=[]
    ref=v["source_registry"]
    for row in v["chinese_rows"]:
        compared=[]
        for src in row["cite_ids"]:
            a=ref[src]
            compared.append({"source":src,"published_drug":a["drug"],
                             "drug_match":a["drug"]==row["drug"],
                             "printed_relative_time_matches":a["relative_timing"]==row.get("timing")
                                  if "timing" in row else None})
        mat.append({"edition":row["edition"],"ref":row["refs"],"clinical_claim":row["scope"],"refs":compared})
    assert mat[0]["refs"][0]==mat[1]["refs"][0] and mat[0]["ref"]!=mat[1]["ref"]
    assert mat[2]["refs"]==mat[3]["refs"] and mat[2]["ref"]!=mat[3]["ref"]
    assert len([r for r in mat if not all(i["drug_match"] for i in r["refs"])])==5
    assert mat[4]["refs"][0]["printed_relative_time_matches"] is False
    assert mat[4]["refs"][0]["source"]==mat[5]["refs"][0]["source"]=="R9402-2013"
    assert [mat[i]["refs"][0]["drug_match"] for i in (4,5,6,7)]==[True,False,True,True]
    m=v["mature"]["population_rows"]
    matches=[]
    for i,r in enumerate(m):
        official = r["median"]+r["os14"]+r["os20_probable"]+r["hr"]
        quoted = v["bjuh_news"]["raw_arrays"][i]
        matches.append(sum(a==b for a,b in zip(official,quoted)))
        assert all(earlier>=later for earlier,later in zip(r["os14"],r["os20_probable"]))
    assert matches==[10]*4
    news = v["domestic_launch"]
    all_rows=[r for r in m if r["population"]=="all"]
    med=[r["study"] for r in all_rows if r["median"][1]==news["chosen_all_fields"]["median_os"]]
    p20=[r["study"] for r in all_rows if r["os20_probable"][1]==news["chosen_all_fields"]["probable_os20"]]
    both=sorted(set(med)&set(p20))
    assert med==["R9402"] and p20==["E26951"] and not both
    assert all_rows[1]["median"][0]==all_rows[1]["median"][1]
    del_selected=[r for r in m if r["population"]=="codeleted" and r["median"][1]==news["codeletion_median_os"]]
    assert len(del_selected)==1 and del_selected[0]["hr"][3]>.05
    cond_wald = [dict(study=r["study"], population=r["population"], **wald95(r["hr"])) for r in m]
    assert cond_wald[1]["p_rounding_envelope"][0]>.05
    assert cond_wald[2]["p_rounding_envelope"][0]>.05
    assert cond_wald[3]["p_rounding_envelope"][1]<.05
    calendar=[]
    for row in v["mature"]["clocks"]:
        start,cut = [date.fromisoformat(row[k]) for k in ("earliest_start_from_month","cutoff")]
        days=(cut-start).days
        years=days/365.2425
        calendar.append({"study":row["study"],"conservative_max_days":days,"conservative_max_years":years,
            "published_survivor_range_upper_years":row["survivors_range_upper"],
            "crude_alive_at_lock_percent":100*row["alive"]/row["total"],
            "codeletion_percent_in_assessed":100*row["codeletion_n"]/row["assessed_n"],
            "codeletion_percent_if_randomized_denominator":100*row["codeletion_n"]/row["total"]})
        assert row["survivors_range_upper"] <= years < 24 < news["followup_years"]
    o=v["older"]
    e_conversion = [a/12 for a in o["e26951_2013"]["median_os_months"]]
    assert [round(a,1) for a in e_conversion] == m[0]["median"]
    assert sum(o["r9402_2004"]["arms"])==o["r9402_2004"]["n"]
    assert (o["r9402_2004"]["n"]-m[2]["n"])==2
    assert o["r9402_2013"]["median_os_codeleted"][0]==m[3]["median"][0]
    assert abs((o["r9402_2013"]["median_os_codeleted"][1]-m[3]["median"][1])-1.5)<1e-10
    assert sum(o["catnon_2021"]["arms"])==o["catnon_2021"]["n"]==751
    assert 0.99 < o["catnon_2017"]["enrolled_at_cutoff"]/o["catnon_2017"]["planned_n"] < 1
    # Different tests had differently printed confidence levels; keep as source labels.
    assert o["catnon_2021"]["ci_level_concurrent"]!=.95
    assert o["perry"]["hr_os"][3]==.055 and o["perry"]["mgmt_unmethylated_n"]==189
    print(json.dumps({"status":"PASS","checked_ref_roles":mat,
          "identical_beijing_news_numeric_fields_by_row":matches,
          "domestic_launch_fingerprint":{"median_4_8_for_added_group_matches":med,"probable_20_y_os_16_8_matches":p20,
                 "common_trial_for_the_two_fields":both,"codeletion_14_2_primary_original":del_selected[0]},
          "conditional_wald_public_os":cond_wald,"calendar_and_percentages":calendar,
          "version_controls":{"older_e26951_months_in_years":e_conversion,
                  "r9402_mature_codeleted_median_shorter_by_years":1.5,
                  "r9402_2004_n_minus_2022_n":2,
                  "catnon_2017_earlier_freeze_fraction":o["catnon_2017"]["enrolled_at_cutoff"]/o["catnon_2017"]["planned_n"],
                  "catnon_2021_factorial_arm_sum":sum(o["catnon_2021"]["arms"])}
         },ensure_ascii=False,indent=2))
if __name__=="__main__":
    main()
