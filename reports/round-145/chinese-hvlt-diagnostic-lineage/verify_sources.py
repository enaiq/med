"""Link two independently transcribed tables to the offline analysis inputs."""
import json
from pathlib import Path


def get(p):
    return json.loads(Path(__file__).with_name(p).read_text(encoding="utf-8"))


def main():
    a=get("sources.json")
    i=get("inputs.json")
    refs={x["id"]:x for x in a["sources"]}
    assert len(refs)==len(a["sources"])==7
    assert all(x["doi"].startswith("10.") and x["landing"].startswith("https://") for x in refs.values())
    s=refs["shi"]["fields"]
    t=i["shi"]
    n=t["published_group_n"]
    assert s["group_n_normal_amci_ad_all_dementia"]==[n[k] for k in ("normal","mci","ad","dementia")]
    assert s["table1_means_centi"]==[x["trials"]+[x[k] for k in ("total_learning","recognition","total_score")] for x in t["table_1_means_centi"]]
    assert s["amci_roc_rows"]==[[x[k] for k in ("cut","se_milli","sp_milli")] for x in t["mci_roc"]]
    assert s["table2_prior_pct"]==t["table_2_prior_percent"]
    assert s["table2_rows_cut_se_sp_ppv_npv"]==[
        [x[k] for k in ("cut","se_milli","sp_milli","ppv_centi","npv_centi")] for x in t["table_2"]]
    assert s["table2_positive_rule"]=="X<c in cutoff column"

    z=refs["jiang"]["fields"]
    h=i["jiang"]
    assert z["ad_recruited_excluded_retained"]==[h[k] for k in ("clinic_AD_initial","clinic_AD_excluded","clinic_AD_methods_finite")]
    assert z["table7_headers"]==h["table_7_header"]
    assert z["table7_sex_and_chi_square"]==h["table_7_sex_mf"]+[h["table_7_printed_sex_chisq"]]
    assert z["table7_t_rows"]==h["table_7_t_inputs"]
    assert z["table6_control_total_recall"]==[h["table_6_control_total_recall"],h["table_6_control_n"]]
    assert z["table8_ad_rates_milli"]==h["table_8_roc"]["ad"]
    assert z["table8_mci_rates_milli"]==h["table_8_roc"]["mci"]
    u=h["ad_cut16_5_auc"]
    assert z["auc_ad_total_recall"]==[u[k] for k in ("abstract","table8","discussion","cut")]+u["rates_milli"]
    v=h["retake"]
    assert z["retest_n_abstract_invited_excluded_table"]==[v[k] for k in ("n_abstract","n_invited","n_excluded","n_table1")]
    assert z["retest_direct_mean_centi"]==v["direct_means_centi"]
    assert z["retest_r_text_table"]==[v[k] for k in ("total_recall_r_body","total_recall_r_table")]
    assert refs["shi_abstract"]["fields"]["amci_cut_and_rates"]==s["amci_roc_rows"][0]==z["repeats_shi_amci_cut_and_rates"]

    c=i["citations"]
    assert s["amci_roc_rows"][0][1:]==c["shi_mci_rate_pair_milli"]
    assert c["jiang_mci_rate_pair_milli"]==z["table8_mci_rates_milli"][0]
    assert refs["cn2018"]["fields"]["mci_se_sp_milli"]==refs["cn2022"]["fields"]["mci_se_sp_milli"]==c["shi_mci_rate_pair_milli"]
    labels=[refs[k]["fields"]["inline_ref"] for k in ("cn2022","cn2024","cn2025")]
    assert labels==c["cn_ref_labels"]
    assert refs["cn2022"]["fields"]["actual_doi"]==refs["shi"]["doi"]
    assert refs["cn2024"]["fields"]["actual_doi"]==refs["cn2025"]["fields"]["actual_doi"]==refs["jiang"]["doi"]

    out={"checking_boundary":"offline cross-check of aggregate source transcriptions; see official landing pages for source verification",
         "source_entries":len(refs),"shi_published_bayes_rows":len(s["table2_rows_cut_se_sp_ppv_npv"]),
         "jiang_roc_aggregate_cells":sum(len(x) for k in ("table8_ad_rates_milli","table8_mci_rates_milli") for x in z[k]),
         "domestic_reference_labels":labels,"values_match":True,
         "pinned_tree_entries":a["scope"]["pinned_tree_entries"],"targeted_text_files_read":a["scope"]["targeted_text_files_read"]}
    print(json.dumps(out,ensure_ascii=False,sort_keys=True,indent=2))


if __name__=="__main__":
    main()
