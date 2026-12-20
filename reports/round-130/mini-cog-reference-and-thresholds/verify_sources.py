#!/usr/bin/env python3
"""Offline verification of manual aggregate transcriptions against the source manifest."""
from hashlib import sha256
import json
from pathlib import Path

base=Path(__file__).resolve().parent
inp,src=(base / j for j in ("inputs.json","sources.json"))
data=json.loads(inp.read_text(encoding="utf-8"))
s=json.loads(src.read_text(encoding="utf-8"))
records={r["id"]:r for r in s["sources"]}
g,z,l,y=(data[k] for k in ("guideline","zhang","li","yang"))

def j(seq):
    return "|".join("NA" if x is None else str(x) for x in seq)

def c(row, keys=("tp","fn","tn","fp")):
    return j(row[k] for k in keys)

ck={}
ck["china_mci_consensus_2025"]={"citation":str(g["ref"]),"MCI_AUC_Se_Sp":j(g["mini_cog_figure"])}
ck["abayomi_meta_2024"]={label+"_studies_N_AUC_Se_Sp":j(g[key][k] for k in ("studies","n","auc","se","sp"))
                        for key,label in (("meta_mci","MCI"),("meta_dementia","dementia"),("meta_combined","combined"))}
ck["abayomi_meta_2024"].update({"figure2_"+label+"_TP_FN_TN_FP":c(g["meta_published_mci_aggregate"][key])
                                for key,label in (("thailand","Thai"),("iran","Iran"))})
t=g["thai_original"]
ck["limpawattana_thai_2021"]={
    "MiniCog1_classes_and_positive":j((t["nmild"],t["ncn"],t["table1_mc1"]["true_positive"],t["table1_mc1"]["false_positive"])),
    **{"MiniCog"+k+"_Se_Sp_AUC":j(t["table2_mc"+k][k2] for k2 in ("se","sp","auc")) for k in ("1","2")}}
ck["zhang_china_2020"]={
    "population":j(z[k] for k in ("n_enrolled","n_dementia_excluded","n_baseline_analyzed","n_followup")),
    "baseline_MiniCog_TP_FN_TN_FP":c(z["baseline"]["mini_cog"]),
    "baseline_AD8_TP_FN_TN_FP":c(z["baseline"]["ad8"]),
    "kappas":j(z[k][j]["published_kappa"] for k in ("normal","mci") for j in ("mini_cog","ad8"))}
for sub,tname in (("normal","table3"),("mci","table4")):
    for k,short in (("mini_cog","minicog"),("ad8","ad8")):
        ck["zhang_china_2020"][f"{tname}_{short}_TN_FP_FN_TP"]=c(z[sub][k],("tn","fp","fn","tp"))
ck["li_cangzhou_2018"]={
    "initial_and_analysed":j((l["n_initial"],l["n_analysis"],*l["groups_final"])),
    "MiniCog_TP_FN_TN_FP":c(l["mini_cog"]),"MMSE_TP_FN_TN_FP":c(l["mmse"]),
    "NPV_and_J_in_abstract":j((l["mmse"]["npv"],l["mini_cog"]["youden"],l["mmse"]["youden"])),
    **{k+"_age_mean":j(l["age_groups"][s][k][0] for s in ("mci","control")) for k in ("text","table1")},
    "table2_chi2":j(l["printed_test"][k] for k in ("se_chi2","sp_chi2"))}
ck["yang_zhejiang_2016"]={
    "reference_group_counts":j(y[k] for k in ("n_dem_baseline","n_control_baseline","n_dem_estimation_prose","n_control_estimation_prose")),
    "MiniCog_positive_and_rates":j(y["table2"]["mini_cog"][k] for k in ("n_positive","se","sp","auc")),
    "serial_mmse_ad8_PPV_with_interval":j((y["serial_ppv_mmse_ad8"]["point"],*y["serial_ppv_mmse_ad8"]["ci"]))}
ck["yuan_inpatients_2021"]={"Yang_AUC_Se_Sp_percent":j(y["downstream_triplet"])}
for rid,value in ck.items():
    assert value==records[rid]["printed"],rid
for name,doi in (("china_mci_consensus_2025","10.3760/cma.j.cn112137-20240612-01322"),
                 ("zhang_china_2020","10.3877/cma.j.issn.2095-8757.2020.02.005"),
                 ("li_cangzhou_2018","10.1097/MD.0000000000010966"),
                 ("wang_china_report_2024","10.16150/j.1671-2870.2024.03.001"),
                 ("yang_zhejiang_2016","10.1371/journal.pone.0168949"),
                 ("abayomi_meta_2024","10.1371/journal.pone.0298686")):
    assert records[name]["doi"]==doi and records[name]["locator"]
for r in records.values():
    for k in ("url","alternate"):
        if k in r:
            assert r[k].startswith("https://")
            assert not any(b in r[k].lower() for b in (".pdf","/pdf/","download","supplement"))
assert s["baseline"]["commit"]=="7ed91deeb92340f95d68064f77d21702fa6ad8e9ade0d5a82428474e733d1e98"
print(json.dumps({"source_records":len(records),"manual_field_groups_checked":{k:len(v) for k,v in ck.items()},
                  "input_and_source_manifest_sha256":{k.name:sha256(k.read_bytes()).hexdigest() for k in (inp,src)},
                  "scope":"Offline integrity of aggregate transcription and landing-page locators; publisher-byte checks are separate."},
                 indent=2,sort_keys=True))
