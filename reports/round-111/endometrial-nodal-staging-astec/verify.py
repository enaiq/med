#!/usr/bin/env python3
"""Reproduce aggregate arithmetic; optionally verify named public JATS inputs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
NORM = NormalDist()
C = NORM.inv_cdf(0.975)


def jsonfile(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def rounded_interval(x, d=2):
    e = 5 * 10 ** (-d-1)
    return x-e, x+e


def p_two_sided(z):
    return math.erfc(abs(z) / math.sqrt(2))


def wald_check(row, p_digits=2):
    h, l, u, p = row
    h0, h1 = rounded_interval(h)
    l0, l1 = rounded_interval(l)
    u0, u1 = rounded_interval(u)
    p0, p1 = rounded_interval(p, p_digits)
    centers = math.sqrt(l0*u0), math.sqrt(l1*u1)
    se_min = math.log(u0/l1)/(2*C)
    se_max = math.log(u1/l0)/(2*C)
    # These extrema are interval bounds even when center and width are dependent.
    p_from_hr_and_width = p_two_sided(math.log(h1)/se_min), p_two_sided(math.log(h0)/se_max)
    witness = None
    if max(h0, centers[0]) <= min(h1, centers[1]):
        for i in range(101):
            hl = l0 + (l1-l0)*(i+.5)/101
            for j in range(101):
                hu = u0 + (u1-u0)*(j+.5)/101
                hh = math.sqrt(hl*hu)
                hp = p_two_sided(math.log(hh)/(math.log(hu/hl)/(2*C)))
                if h0 < hh < h1 and p0 < hp < p1:
                    witness = [hh, hl, hu, hp]
                    break
            if witness:
                break
    return {
        "point_rounding": [h0, h1],
        "possible_log_wald_centers": list(centers),
        "center_intersection": max(h0, centers[0]) <= min(h1, centers[1]),
        "p_rounding": [p0, p1],
        "p_from_hr_and_ci_width_bound": list(p_from_hr_and_width),
        "p_intersection": max(p0, p_from_hr_and_width[0]) <= min(p1, p_from_hr_and_width[1]),
        "compatible_log_wald_example_hr_lo_hi_p": witness,
        "point_beyond_upper_bound_minimum_at_print_precision": max(0, h0-u1)
    }


def as_pct(x,y):
    return 100*x/y


def calculate(x):
    a=x["astec"]
    g,t,c=a["gocm_and_translation"],a["surgical_publication"],a["csco_early_account"]
    rt=a["radiotherapy_combined_publication"]
    s,f,pa=x["sentor"],x["fires"],x["panici"]
    assert sum(g["arm_counts"]) == sum(t["arm_counts"]) == t["total"]
    assert t["total"]-sum(t["excluded_by_arm"]) == t["adjusted_total"]
    assert sum(rt["components_astec_en5"]) == sum(rt["arms_observation_external_beam"]) == rt["total"]
    names=("hr","lower","upper","p")
    copied=[names[i] for i in range(4) if g["adjusted_named_dfs"][i]==g["adjusted_os"][i]]
    kept=[names[i] for i in range(4) if g["adjusted_named_dfs"][i]==t["adjusted_rfs"][i]]
    assert copied==["upper","p"] and kept==["hr","lower"]
    assert c["total"] == t["total"]
    assert c["deaths_lymph_standard"] == t["deaths_standard_lymph"][::-1]
    assert c["recurrence_or_death_lymph_standard"] == t["recurrence_or_death_standard_lymph"][::-1]
    assert c["unadjusted_os_hr_p"] == [t["unadjusted_os"][i] for i in (0,3)]
    assert c["unadjusted_rfs_hr_p"] == [t["unadjusted_rfs"][i] for i in (0,3)]
    rows={
        "review_adjusted_dfs_label":wald_check(g["adjusted_named_dfs"]),
        "surgery_adjusted_os":wald_check(t["adjusted_os"]),
        "surgery_adjusted_rfs":wald_check(t["adjusted_rfs"]),
        "surgery_unadjusted_rfs":wald_check(t["unadjusted_rfs"],3),
        "archive_disease_specific_recurrence_free":wald_check(t["unadjusted_disease_specific_rfs_nlm"]),
        "publisher_pdf_alternate_extraction_disease_specific_recurrence_free":wald_check(t["unadjusted_disease_specific_rfs_pub_pdf_index_alternate"])
    }
    assert not rows["review_adjusted_dfs_label"]["center_intersection"]
    assert not rows["review_adjusted_dfs_label"]["p_intersection"]
    assert rows["surgery_adjusted_os"]["compatible_log_wald_example_hr_lo_hi_p"]
    assert rows["surgery_adjusted_rfs"]["compatible_log_wald_example_hr_lo_hi_p"]
    assert rows["archive_disease_specific_recurrence_free"]["point_beyond_upper_bound_minimum_at_print_precision"] > .21
    assert rows["publisher_pdf_alternate_extraction_disease_specific_recurrence_free"]["compatible_log_wald_example_hr_lo_hi_p"]
    other=sum(s["other_high_grade_by_histology"].values())
    assert s["grade3_endometrioid"]+other == s["high_grade"]
    assert s["grade2_endometrioid"]+s["high_grade"] == s["enrolled"] == s["protocol_pelvic_all"]
    assert s["fallback_detected_positive"]+s["mapped_sentinel_detected_positive"] == s["algorithm_detected_positive"]
    assert s["csg2023_detection"] == [s["algorithm_detected_positive"],s["node_positive"]]
    assert s["true_negative"]+s["node_positive"] == s["enrolled"]
    fn = s["node_positive"]-s["algorithm_detected_positive"]
    s_rates=[as_pct(s["algorithm_detected_positive"],s["node_positive"]),as_pct(s["true_negative"],s["true_negative"]+fn),as_pct(fn,s["node_positive"])]
    assert [round(v,1) for v in s_rates] == s["reported_rates_percent"]
    fires_clean = f["successful_mapping"]-f["node_positive_mapped"]
    fires_fn_mapped=f["node_positive_mapped"]-f["detected_positive_sentinel"]
    f_rates=[as_pct(f["detected_positive_sentinel"],f["node_positive_mapped"]),as_pct(fires_clean,fires_clean+fires_fn_mapped),as_pct(fires_fn_mapped,f["node_positive_mapped"])]
    assert [round(v,1) for v in f_rates] == f["reported_rates_percent"]
    assert round(as_pct(f["successful_mapping"],f["paired_reference"])) == f["csg2023_mapping_pct"]
    assert f["csg2023_adjacent_n"]==f["recruited"] and sum(pa["arms_eligible"])==pa["n_eligible"]
    return {
        "astec": {
            "randomized_total_gap":t["total"]-g["total"],
            "review_rfs_fields_equal_adjacent_review_os":copied,
            "review_rfs_fields_equal_original_adjusted_rfs":kept,
            "analysis_N_after_footnote_exclusions":t["adjusted_total"],
            "true_trial_P_absolute_difference_rfs_vs_review":abs(t["adjusted_rfs"][-1]-g["adjusted_named_dfs"][-1]),
            "disease_specific_recurrence_free_nlm_point_above_upper":round(t["unadjusted_disease_specific_rfs_nlm"][0]-t["unadjusted_disease_specific_rfs_nlm"][2],2),
            "wald_diagnostics":rows
        },
        "sentor": {
            "other_high_grade":other,
            "difference_ascribed_to_grade_3_endometrioid":s["gocm_chinese_high_grade_endometrioid"]-s["grade3_endometrioid"],
            "high_grade_without_published_actual_para_aortic_reference_count":s["high_grade"]-s["para_aortic_high_grade_actual"],
            "actual_para_aortic_reference_percent":as_pct(s["para_aortic_high_grade_actual"],s["high_grade"]),
            "algorithm_sensitivity_npv_fnr_pct":s_rates,
            "mapped_specimen_contribution_among_all_nodal_positives_pct":as_pct(s["mapped_sentinel_detected_positive"],s["node_positive"]),
            "fallback_contribution_among_all_nodal_positives_pct":as_pct(s["fallback_detected_positive"],s["node_positive"])
        },
        "fires": {
            "recruitment_increment_over_paired_reference":f["recruited"]-f["paired_reference"],
            "success_among_paired_and_among_all_recruited_pct":[as_pct(f["successful_mapping"],f["paired_reference"]),as_pct(f["successful_mapping"],f["recruited"])],
            "mapped_sensitivity_npv_fnr_pct":f_rates,
            "node_positive_without_mapped_node":f["all_node_positive"]-f["node_positive_mapped"],
            "sentinel_detected_contribution_among_all_nodal_positives_pct":as_pct(f["detected_positive_sentinel"],f["all_node_positive"])
        },
        "controls":{"italian_eligible_randomized_N_sum":sum(pa["arms_eligible"]),"combined_radiotherapy_arm_N_sum":sum(rt["arms_observation_external_beam"]),"csco_unadjusted_event_arm_comparisons_match":True}
    }


def compact(v):
    return re.sub(r"\s+","",v).casefold().replace("·",".").replace("–","-").replace("−","-")


def verify_jats(source, data):
    ident=source["id"]
    fact=source["audited_jats"]
    assert (len(data),hashlib.sha256(data).hexdigest()) == (fact["bytes"],fact["sha256"]), ident
    root=ET.fromstring(data)
    assert root.findtext(".//article-id[@pub-id-type='doi']").casefold()==source["doi"].casefold()
    def extract(prefix):
        node=next(t for t in root.findall(".//table-wrap") if (t.findtext("label") or "").strip().rstrip(".")==prefix)
        return compact("".join(node.itertext()))
    if ident=="astec_surgery":
        tab=extract("Table 8")
        for needle in ("(n=1408)", "1.46(1.11-1.23)0.01", "(n=1337", "1.04(0.74-1.45)0.83", "1.25(0.93-1.66)0.14"):
            assert needle in tab, (ident,needle)
    if ident=="sentor":
        assert "grade3endometrioid35" in extract("Table 1")
        assert "para-aorticlymphadenectomyb101(80.2)" in extract("Table 2")
        body=compact("".join(root.find("body").itertext()))
        assert "24werediagnosedbasedonsentinellymphnodes" in body
        assert "2werediagnosedbasedonside-specific" in body
    if ident=="astec_en5":
        b=compact("".join(root.find(".//abstract").itertext()))
        assert "905(789astec,116en.5)" in b
        assert "observation(453)" in b and "radiotherapy(452)" in b
    if ident=="astec_erratum":
        b=compact("".join(root.find("body").itertext()))
        assert "roystonp,parmarmk" in b and "earlybreastcancertrialists'" in b


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source-dir",type=Path,help="optional directory holding independently obtained named JATS files")
    a=p.parse_args()
    if a.source_dir:
        for s in jsonfile("sources.json")["sources"]:
            if "audited_jats" in s:
                verify_jats(s,(a.source_dir/s["audited_jats"]["file"]).read_bytes())
    print(json.dumps(calculate(jsonfile("source-values.json")),indent=2,ensure_ascii=False))
