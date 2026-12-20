#!/usr/bin/env python3
"""Verify published-cell transcriptions and source locators, no network needed."""
import hashlib
import json
from pathlib import Path

base = Path(__file__).resolve().parent
a = (base / "inputs.json").read_bytes()
b = (base / "sources.json").read_bytes()
x,j = map(json.loads,(a,b))
E = {e["id"]:e for e in j["sources"]}
assert len(E)==len(j["sources"])
for e in E.values():
    assert e["link"].startswith("https://") and e["locator"] and e["title"] and e["type"]
h, v, l = (x[k] for k in ("huang","valente","lu"))
fmt=lambda xs: "|".join(str(x) for x in xs)
hs=E["Huang_2016"]["printed"]
assert hs["full_n"]==h["total"]["n"]
assert hs["full_moments"]==fmt(h["total"][k] for k in ("mean","sd"))
rg={a["field"]:a for a in h["table1"]}
d=rg["dementia"]
assert hs["complete_dementia_moments"]==fmt(f"{n}@{m:.2f}±{s:.2f}" for n,m,s in zip(d["n"],d["mean"],d["sd"]))
assert hs["adjacent_stat_pair"]==fmt(rg[k]["stat"] for k in ("selfcare","dementia"))
rg2={a["field"]:a for a in h["table2"]}
for key in ("dementia","cohabit"):
    assert hs["regression_"+key]==fmt(f"{rg2[key][k]:.3f}" if k=="std_b" else rg2[key][k] for k in ("b","se","std_b","t","p"))
vs=E["Valente_2011"]["printed"]
assert vs["table3_n"]==fmt(v["table3"]["n"])
assert vs["table3_zbi_mean_sd"]==fmt(f"{m}±{s}" for m,s in zip(v["table3"]["mean"],v["table3"]["sd"]))
assert vs["table4_total"]==fmt(v["table4_total"][k] for k in ("n","mean","sd"))
ds=E["deVugt_2006"]["printed"]
assert ds["counts_ad_ftd"]==fmt(x["inv_pub"]["de_vugt"][k] for k in ("ad","ftd"))
assert ds["general_burden_higher"]==x["inv_pub"]["de_vugt"]["burden_higher"]
ls=E["Lu_2009"]["printed"]
assert ls["n"]==l["n"] and ls["alpha"]==l["alpha"]
assert ls["loading_item7"]==l["item7_loading"] and ls["threshold"]==l["retention_threshold"]
assert ls["cfa"]==fmt(l["cfa"][k] for k in ("chi2","df","rmsea"))
assert E["Chinese_consensus_2026"]["printed"]["referenced_doi"]==E["Lu_2009"]["doi"]
assert E["Chinese_consensus_2026"]["printed"]["reference"]==33
out={
 "source_locators":list(E),"baseline":j["baseline"]["commit"],
 "packaged_transcription_sha256":{"inputs.json":hashlib.sha256(a).hexdigest(),"sources.json":hashlib.sha256(b).hexdigest()},
 "checks":["Huang total, Table 1 neighboring F cells and moments, Table 2 two printed rows",
           "Valente Table 3 self-perception strata and Table 4 overall", "De Vugt original contrast",
           "Lu sample loadings and CFA; consensus cites Lu directly"],
 "note":j["provenance_note"]
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
