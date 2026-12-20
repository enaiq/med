#!/usr/bin/env python3
"""Validate source inventory, edition references and roles in the offline report."""
from pathlib import Path
from urllib.parse import urlparse
import json

root=Path(__file__).resolve().parent
S=json.loads((root/"sources.json").read_text(encoding="utf-8"))
I=json.loads((root/"inputs.json").read_text(encoding="utf-8"))
r=(root/"report-zh.md").read_text(encoding="utf-8")
X={x["id"]:x for x in S["sources"]}
assert len(X)==len(S["sources"])==12
for key,x in X.items():
    u=urlparse(x["url"])
    assert u.scheme=="https" and u.netloc and not u.fragment and not u.query
    assert not any(t in u.path.lower() for t in (".pdf", ".zip", ".xlsx", "/download", "/supplement"))
    assert x["url"] in r and x["position"] and x["published_fields"]
assert I["round"]==S["round"]==149
assert S["dedup"]["target_texts"]==S["dedup"]["read_texts"]==500
assert S["dedup"]["tree_paths"]==6892
assert S["dedup"]["exact_new_field_collisions"]==0
assert S["prior_search"]["exact_matching_items_visible"]==0
assert I["Han2012"]["table_print_page"]==551
assert I["Han2012"]["n"]==42 and I["Han2012"]["n_stroke"]==16
refs={int(k):v for k,v in I["Consensus2022"]["refs"].items()}
assert refs=={28:"HO20",29:"SU19",30:"ZH07"}
assert I["Consensus2022"]["article_p_cn"]==1434
assert I["Consensus2022"]["bibliography_p_cn"]==1440
assert I["ChuangFuh2026"]["p_table1"]==104
assert I["Radanovic2007"]["cambridge_table3_page"]==105
assert I["Radanovic2007"]["source_print_table3_page"]==40
assert I["Radanovic2007"]["cambridge_transferred_values"]==I["Radanovic2007"]["source_cdr0_to_05"]
assert r.rstrip().rfind("## 证据边界")>r.rfind("verify_sources.py")
print(json.dumps({"round":149,"repository_tree_paths":S["dedup"]["tree_paths"],
                  "checked_texts":S["dedup"]["read_texts"],
                  "anchors_checked":{k:X[k]["position"] for k in sorted(X)},
                  "cross_reference_fields":[["HA12","GU07"],["NI22_CN","HO20","SU19","ZH07"],["CF26","RA07"]],
                  "course":S["dedup"]["commit"]},indent=2,ensure_ascii=False,sort_keys=True))
