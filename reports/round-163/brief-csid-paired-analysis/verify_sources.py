#!/usr/bin/env python3
"""Offline locator and independently transcribed anchor checks, not a web fetch."""
import json
from pathlib import Path
from urllib.parse import urlsplit

def local(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))

I, S = local("inputs.json"), local("sources.json")
w, p = I["wei2022"], I["prince2011"]
s = {r["id"]:r for r in S["sources"]}
allowed_hosts = {"doi.org", "www.chinagp.net", "pubmed.ncbi.nlm.nih.gov",
                 "pmc.ncbi.nlm.nih.gov", "cjchc.xjtu.edu.cn"}
for r in s.values():
    for name in ("entry", "official_record", "public_text_record"):
        if name in r:
            url = urlsplit(r[name])
            assert url.scheme == "https" and url.hostname in allowed_hosts
            assert not url.query and not url.fragment
            assert not url.path.endswith((".pdf",".doc",".docx",".csv",".xlsx"))
    assert len(r["locators"]) > 0
assert w["doi"] == s["wei2022"]["doi"] and p["doi"] == s["prince2011"]["doi"]
a = s["wei2022"]["anchors"]
b = s["prince2011"]["anchors"]
assert list(w["table2"].values()) == a["table2_cells"] + a["table2_margins"]
assert [w["reported"][k] for k in (
    "brief_positive_pct", "mmse_positive_pct", "chi_square", "positive_jaccard_pct", "kappa")] == a["results_print"]
assert sum(len(rows) for rows in w["table3"].values()) == a["table3_rows"]
for group, label, field, num, den, ink in a["table3_selected_cells"]:
    row, = [r for r in w["table3"][group] if r["label"] == label]
    vals = {"brief_over_n":("brief_positive","n",0), "both_over_either":("both_positive","either_positive",2)}
    nk, dk, ix = vals[field]
    assert [row[nk],row[dk],row["printed_percentages"][ix]] == [num, den, ink]
assert a["citation_map"] == {k:s[v]["doi"] for k,v in (
    ("7","prince2011"),("10","xue2017"),("11","huang2021"))}
assert p["methods_youden_print"] == b["print_formula"]
assert p["combined_positive_strict_lt"] == b["combined_positive_lt"]
for region, field in (("China","china_cognitive"),("Nigeria","nigeria_cognitive")):
    rows = [z for z in p["reported_cognitive_region_rows"] if z["region"] == region]
    values = ["/".join("<"+str(z["threshold_lt"]) for z in rows)]
    values.extend("/".join(z[k] for z in rows) for k in ("sensitivity_pct","specificity_pct","youden"))
    assert values == b[field]
for k, v in I["edition_controls"].items():
    assert v["doi"] == s[k]["doi"]
print(json.dumps({
    "formal_landing_pages_checked":len(s),
    "anchored_dois":{k:v["doi"] for k,v in s.items()},
    "chinese_table2_cells":len(a["table2_cells"]),
    "chinese_table3_selected_anchors":len(a["table3_selected_cells"]),
    "published_citation_number_map":a["citation_map"],
    "reference_prince_cognitive_region_rows_checked":len(p["reported_cognitive_region_rows"]),
    "prior_scope":S["prior_check"]["fixed_baseline"]
},ensure_ascii=False,indent=2))
