"""Check the aggregate constants against a second source transcription."""
import json
from pathlib import Path


def read(n):
    return json.loads(Path(__file__).with_name(n).read_text(encoding="utf-8"))


def main():
    D,S=read("inputs.json"), read("sources.json")
    refs={x["id"]:x for x in S["sources"]}
    assert len(refs)==len(S["sources"])==4
    assert all(r["landing"].startswith("https://") for r in refs.values())
    z=refs["zhao"]["fields"]
    d=D["zhao"]
    assert z["all_n"]==d["study_n"]
    assert z["first_B_failures"]==d["stt_b_noncompletion"]
    assert z["second_B_failures"]==d["stt_b_noncompletion_second_text"]
    assert z["one_min_subsample_n"]==d["stt_b_first_minute_groups"]
    assert z["one_min_scores_among_missing_full"]==d["under_1min_with_no_full_b"]
    strata=d["strata"]
    assert z["strata_n"]==[x["n_nc_mci_ad"] for x in strata]
    assert z["table2_A_B_cut_seconds"]==[x["table2_cut"] for x in strata]
    assert z["table2_roc_A_B_SeSp_milli"]==[x["table2_roc_milli"]["A"]+x["table2_roc_milli"]["B"] for x in strata]
    for label in ("A","B"):
        assert z["table1_"+label+"_M_SD_F"]==[
            [x["table1_"+label][k] for k in ("means","sds","f")] for x in strata]
    assert z["table2_g1_auc_ci_Z"]==[d["stratum1_auc"][k] for k in ("a","b","a_ci","b_ci","comparison_z","comparison_p")]
    a,b=refs["yu"]["fields"],D["yu"]
    for label in ("A","B"):
        assert a["forest_"+label+"_milli"]==[x[label] for x in b["forest_rows"]]
    assert a["forest_pooled_A_B_milli"]==[b["pooled_forest_milli"][k] for k in ("A","B")]
    assert a["forest_caption_n_G4_ad"]==b["stratum4_caption_ad"]
    assert a["actual_source_doi"]==refs["zhao"]["doi"]
    q=refs["cn25"]["fields"]
    c=D["chinese_consensus"]
    assert q["table5_target"]==c["table5_primary_endpoint"] and q["table5_unit"]==c["table5_heading_unit"]
    assert q["sample_thresholds"]==c["table5_age_education_examples"]
    assert refs["scd"]["fields"]["zhao_marker"]==c["scd_reference"] and refs["scd"]["fields"]["zhao_doi"]==refs["zhao"]["doi"]
    print(json.dumps({"source_entries":len(refs),"source_consistency":"independently transcribed aggregate fields match offline",
                      "audit_tree_items":S["scope"]["pinned_tree_entries"],"files_checked":S["scope"]["targeted_text_files_read"],
                      "zhao_number_of_strata":len(strata),"yu_number_of_C20_forest_rows":2*len(b["forest_rows"]),
                      "attached_person_records":0},ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
