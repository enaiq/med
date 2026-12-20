#!/usr/bin/env python3
"""Verify packaged printed-cell locators and transcription fingerprints offline."""
import hashlib
import json
from pathlib import Path

base = Path(__file__).resolve().parent
inp_b = (base / "inputs.json").read_bytes()
src_b = (base / "sources.json").read_bytes()
inp, src = map(json.loads,(inp_b,src_b))
E = {x["id"]:x for x in src["entries"]}
assert len(E)==len(src["entries"])
for e in E.values():
    assert e["link"].startswith("https://")
    assert e["locator"] and e["scope"] and e["title"]

L = inp["liu"]
l = E["Liu_2026"]["transcription"]
cats = {x["key"]:x for x in L["categorical"]}
fmt = lambda xs: "|".join(str(x) for x in xs)
assert int(l["total"]) == L["total"]
assert l["group_n"] == fmt(L["groups"])
assert l["stats_f"] == fmt(f"{o['f']:.3f}" for o in L["continuous"])
assert [o["key"] for o in L["continuous"]]==["MEM","EF","hippocampus","entorhinal","middle_temporal"]
assert l["mid_temp_p"] == L["continuous"][-1]["p_print"]
assert l["stroke"] == fmt([*cats["stroke"]["yes"],cats["stroke"]["chi2"],cats["stroke"]["p_print"]])
assert int(l["tool_max"]) == L["reported_scale"]["maximum_total"]

K = inp["kaufer"]
k = E["Kaufer_2000"]["transcription"]
assert k["retest"] == fmt([K["retest_n"],f"{K['retest_r_severity']:.2f}",f"{K['retest_r_distress']:.2f}",K["printed_p_upper"]])
assert k["results_counts"] == fmt([K["results_npi_any"],K["results_npi_q_any"]])
assert int(k["table_total"]) == K["participants"]
assert k["table1_observed_minima"] == fmt(K["table1_observed_symptom_score_min"][c] for c in ("npi","npi_q"))
assert k["table4_sum"] == fmt(sum(K["table4"][c]) for c in ("npi_any","npi_q_any","npi_moderate_severe","npi_q_moderate_severe"))
C = E["Chinese_consensus_2026"]["transcription"]
assert C["attached_citations"] == "29|30"
assert C["attached_dois"] == fmt(E[c]["doi"] for c in ("Wu_2010","Ma_2010"))
out = {
    "verified_landing_locators":list(E),
    "transcription_checks":["Liu group denominators and F presentation","Liu stroke and instrument labels",
         "Kaufer retest correlations and printed symptom totals",
         "Kaufer Table 1 minima and Table 4 count sums","Two Chinese cited versions and DOI order"],
    "repo_baseline":src["audit_baseline"]["commit"],
    "packaged_transcription_sha256": {"inputs.json":hashlib.sha256(inp_b).hexdigest(),
                                        "sources.json":hashlib.sha256(src_b).hexdigest()},
    "note":src["provenance_note"],
}
print(json.dumps(out,ensure_ascii=False,indent=2,sort_keys=True))
