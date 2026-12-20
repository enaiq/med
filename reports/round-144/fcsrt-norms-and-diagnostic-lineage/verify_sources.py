"""Cross-check frozen manual transcriptions against the analysis constants, offline."""

import json
from pathlib import Path


def main():
    def read(name):
        return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))
    d = read("inputs.json")
    s = read("sources.json")
    a = {r["id"]: r for r in s["sources"]}
    ext = s["scope"]
    assert len(a) == len(s["sources"]) == 9
    assert all(r["landing"].startswith("https://") and r["doi"].startswith("10.") for r in a.values())
    assert ext["targeted_core_text_files_read"] == 429 and ext["distinct_core_field_hits"] == 0

    j = a["lu2026"]["fields"]
    t = d["taiwan"]
    assert j["n_male_female"] == t["n"]
    for pop in t["demographic"]:
        pref = pop["name"]
        assert j[pref + "_male_female"] == list(map(list, zip(pop["mean"],pop["sd"])))
        assert j[pref + "_t_p"] == [pop["reported_t"],pop["reported_p"]]
    for row, field in zip(t["recall"],["ifr_z_p_bound","dfr_z_p"]):
        assert [row["z"],row["reported_p"]] == j[field]
    assert j["ceiling_pct"] == [t["ceiling_percent"][q] for q in ("ITR","CE","DTR","IFR","DFR")]
    keys=("n","mean","sd","min","max")
    assert j["dtr_edu_rows"] == [[row[k] for k in keys] for row in t["dtr_education"]]
    assert j["dtr_total"] == [t["dtr_total"][k] for k in keys]
    assert j["itr_sex_coefficients_thousandths"] == t["table3_itr_sex_trials_thousandths"] + [t["table3_itr_sex_total_thousandths"]]

    j = a["zhou2021"]["fields"]
    q = d["ruijin"]
    assert j["n"] == q["n"] and j["summary_r_p"] == [q["summary_r"],q["summary_p"]]
    assert j["table_2_delayed"] == [[x["r"],x["p"]] for x in q["table"]]

    j = a["lemos_bvftd"]["fields"]
    q = d["diagnostic"]
    assert j["group_n_ad_bvftd_controls"] == [q["case_n"],q["comparison_n"],q["healthy_controls"]]
    assert j["intact_ad_bvftd"] == [q["case_intact"],q["comparison_intact"]]
    assert j["model_se_sp_accuracy_pct"] == [q["paper_sensitivity_pct"],q["paper_specificity_pct"],q["paper_accuracy_pct"]]
    assert j["ad_impaired_odds_ratio"] == q["paper_odds_ratio"]

    c = d["citation"]
    cp = {}
    for id,key,ref in (("china2018","guideline_2018",None),("china2022","consensus_2022",64),
                       ("china2024","consensus_2024",79),("china2025","consensus_2025",20)):
        z = a[id]["fields"]
        assert z["mci_to_ad_prediction_in_sentence"] and z["mci_sensitivity_specificity_pct"] == c[key]
        assert z.get("inline_reference") == ref
        if ref is not None:
            assert z["resolved_doi"] == a["lemos_baseline"]["doi"]
        cp[id] = {"inline_marker":ref,"pair_pct":c[key]}
    assert list(a["lemos_baseline"]["fields"].values()) == [
        c["upstream_validation_n"],c["upstream_mci_total_recall_auc"],c["upstream_ad_total_recall_auc"]]
    z = a["lemos_followup"]["fields"]
    assert list(z.values()) == [c["longitudinal_amci_n"],c["longitudinal_months"],c["longitudinal_conversion_percent"]]

    print(json.dumps({"source_entries":len(a),"transcribed_fields_match_inputs":True,
                      "domestic_inline_markers":cp,"native_final_pdf_itr_sign":"+0.038",
                      "pinned_tree_entries":ext["pinned_tree_entries"],
                      "targeted_core_text_files_read":ext["targeted_core_text_files_read"],
                      "verification":"offline manual-transcription consistency; see linked articles for original publication"
                     },ensure_ascii=False,sort_keys=True,indent=2))


if __name__ == "__main__":
    main()
