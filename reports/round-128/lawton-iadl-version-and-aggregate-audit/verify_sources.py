#!/usr/bin/env python3
"""Verify exact public aggregate transcriptions and locator index offline."""
import hashlib
import json
from pathlib import Path

p=Path(__file__).resolve().parent
i=(p/"inputs.json").read_bytes()
s=(p/"sources.json").read_bytes()
x, j = map(json.loads,(i,s))
E = {e["id"]:e for e in j["sources"]}
assert len(E)==len(j["sources"])
assert all(z["url"].startswith("https://") and z["locator"] and z["title"] for z in E.values())
fmt=lambda a:"|".join(str(z) for z in a)

L=E["Li_2017_Tianjin"]["transcription"]
t=x["li_tianjin_2017"]
assert t["n"]==L["n"]
assert L["scores_by_cited_inequality"]==f"20={t['score20_count']}|≤{t['cut']}={t['below_or_equal_cut_count']}|{t['method_positive_inequality']}{t['cut']}"
assert L["upper_range3"]==fmt("–".join(str(z) for z in a["range"]) for a in t["table2"][-3:])
assert L["means3"]==fmt(a["mean"] for a in t["table2"][-3:])
assert L["n3"]==fmt(a["n"] for a in t["table2"][-3:])
assert L["printed_pct"]==t["discussion_impaired_percent"]==t["results_reported_percent_below_or_equal"]

A=E["Jian_2014"]["transcription"]
B=E["ADC_Function"]["transcription"]
v=x["jian_2014_and_adc"]
assert A["n_groups"]==fmt(v[k] for k in ("healthy_n","mci_n","dementia_n"))
assert A["sen_spe"]==fmt(v[k] for k in ("printed_both_sensitivity","printed_both_specificity"))
assert B["iadl_sen_spe"]==fmt(v[k] for k in ("adc_iadl_sensitivity","adc_iadl_specificity"))
assert A["partial_r"]=="ADL|"+v["coefficient"] and B["iadl_r"]==v["adc_coefficient_scale"]+"|"+v["adc_coefficient"]
assert A["cutoff"]==fmt(k+a.replace(">=","≥") for k,a in (("ADL",v["total_rule"]),("IADL",v["iadl_rule"])))

C=E["Tong_Man_2002"]["transcription"]
h=x["tong_man_2002"]
assert C["table6"]==fmt([*h["table6"]["actual_hostel"],*h["table6"]["actual_care_attention"]])
assert C["accuracy_pct"]==h["printed_accuracy_pct"]

Y=E["Yang_2023_CLHLS"]["transcription"]
a=x["yang_clhls_2023"]
assert Y["n"]==a["n"]
assert Y["abstract_results_proportions"]==";".join(fmt(a[k]) for k in ("abstract_groups_pct","results_groups_pct"))
assert Y["est_se_t_examples"]==";".join(fmt(a["rows"][r][2:]) for r in (3,12))
out={"baseline":j["baseline"]["commit"],"verified_landing_locators":list(E),
    "checks":["Tianjin printed totals, limits and means","Jian vs ADC scale-correlation and diagnostic-rate labels",
     "Tong-Man published classification totals","CLHLS printed proportions and Table 3 example cells"],
    "packaged_transcription_sha256":{"inputs.json":hashlib.sha256(i).hexdigest(),"sources.json":hashlib.sha256(s).hexdigest()},
    "note":j["provenance_note"]}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
