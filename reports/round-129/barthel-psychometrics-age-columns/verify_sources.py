#!/usr/bin/env python3
"""Check packaged aggregate transcriptions and source-locator manifest offline."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DB = HERE / "inputs.json"
SRC = HERE / "sources.json"
inp = json.loads(DB.read_text(encoding="utf-8"))
manifest = json.loads(SRC.read_text(encoding="utf-8"))
z, g, w = (inp[x] for x in ("zhang_hainan_2022", "liang_nursing_home_2024", "sichuan_2024"))
src = {x["id"]: x for x in manifest["sources"]}

def join(seq, places=None):
    if places is None:
        return "|".join(map(str, seq))
    return "|".join(format(x, f".{places}f") for x in seq)

t, o, c = [z["table2"][x] for x in ("total", "old", "cent")]
zd = src["Zhang_2022_Hainan"]
gd = src["Liang_2024_Guangzhou"]
wd = src["Wei_2024_Chengdu"]
b, d = z["table3"][1], z["table3"][3]
assert zd["doi"] == "10.1002/crt2.47" and "Table 2 with footnotes" in zd["locator"]
assert gd["doi"] == "10.3389/fpsyg.2024.1352878" and "Limitations" in gd["locator"]
assert wd["doi"] == "10.12182/20240760602" and "Table 2" in wd["locator"]
assert (b["chi2"],b["df"]) == (d["chi2"],d["df"])
checks = {
    "Zhang_2022_Hainan": {
        "sample_sizes": join(x["n"] for x in (t,o,c)),
        "full_alpha": join((x["alpha"] for x in (t,o,c)),3),
        "table2_total_itc": join((x["itc_mean_print"] for x in (t,o,c)),3),
        "grooming_old_cent_pair": join((o["alpha_item"][0],o["itc"][0]),3),
        "stair_old_cent_pair": join((o["alpha_item"][7],o["itc"][7]),3),
        "table3_shared_chi_df": join((b["chi2"], b["df"])),
        "table3_b_aic_bic": join((b["aic"], b["bic"]))
    },
    "Liang_2024_Guangzhou":{
        "flow":join(g[i] for i in ("enrolled","unanalyzed_due_no_eval","unanalyzed_due_missing","analysis_n")),
        "pct":join(g[i] for i in ("non_eval_pct","missing_pct")),
        "comorbidity_counts":join(g["comorbidity_counts"]),
        "text_multiple_pct":g["text_multiple_comorbidity_pct"]
    },
    "Wei_2024_Chengdu":{
        "adln":join(w[i] for i in ("n","non_oral_frailty_n","oral_frailty_n")),
        "selfcare_wald":join(x["wald"] for x in w["bi_coefficients"]),
        "selfcare_beta_se_last":join(w["bi_coefficients"][-1][i] for i in ("beta","se"))
    }
}
for name, obtained in checks.items():
    assert obtained == src[name]["printed"], name
assert (c["alpha_item"][0],c["itc"][0],c["alpha_item"][7],c["itc"][7]) == (
    o["alpha_item"][0],o["itc"][0],o["alpha_item"][7],o["itc"][7])
relevant = ("Oral_frailty_Review","China_NHC_2019","China_WS_T_431_2023","China_LTC_2021",
            "Mahoney_Barthel_1965","Shah_1989","Leung_2007")
assert set(src) == set(relevant) | set(checks)
assert all(x["url"].startswith("https://") and x["locator"] for x in src.values())
assert all(all(k not in x["url"].lower() for k in (".pdf","supplement","download")) for x in src.values())
assert manifest["baseline"]["commit"] == "d7229e24a4f288e60a6c3bcadd4cc6f8d24cc92159a90e89416ba21ba789eb8d"
print(json.dumps({
    "manifest_records":len(src),
    "cross_checked_exact_transcription_fields":sum(map(len,checks.values())),
    "formal_landing_records":list(src),
    "transcription_sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (DB,SRC)},
    "scope":"Offline consistency of manual public aggregate transcriptions and documented source locations; not a live publisher-byte check."
},indent=2))
