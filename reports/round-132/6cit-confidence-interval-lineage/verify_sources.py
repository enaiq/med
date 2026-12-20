"""Verify offline consistency of the publication anchors and frozen transcription."""
import hashlib, json
from pathlib import Path
from urllib.parse import urlsplit

p=Path(__file__).resolve().parent
raw={f:(p/f).read_bytes() for f in ("inputs.json","sources.json","report-zh.md")}
d=json.loads(raw["inputs.json"])
m=json.loads(raw["sources.json"])
doc=raw["report-zh.md"].decode("utf-8")
hosts={"www.zyyjk.com.cn","www.cambridge.org","onlinelibrary.wiley.com","pubmed.ncbi.nlm.nih.gov"}
covered=set()
anchors={}
for s in m["sources"]:
    loc=urlsplit(s["landing"])
    assert loc.scheme=="https" and loc.netloc in hosts and not loc.query and not loc.fragment
    assert f"[{s['key']}]: {s['landing']}" in doc
    assert s["id"] and s["carrier"] and s["publication"]
    anchors[s["key"]]=s["id"]
    for x in s["fields"]:
        assert x["locus"]
        root=x["pointer"][1:]
        assert root in d and d[root]
        covered.add(root)
assert covered==set(d)
assert d["domestic"]["table_page"]==716
assert d["britain"]["rows"][1]["ci"]==[["1.64","3.10"],["0.15","0.28"],["8.02","15.2"]]
assert d["britain"]["rows"][1]["auc"]==["0.85","0.82","0.87"]
assert sum(d["britain"]["all_groups"])==245 and sum(d["britain"]["both_groups"])==150
assert d["germany"]["threshold_rows"][0][1:3]==[217,202]
print(json.dumps({"anchors":anchors,"sha256":{x:hashlib.sha256(v).hexdigest() for x,v in raw.items()},
                  "covered_input_roots":sorted(covered),"scope":"frozen aggregate transcription and source locations"},
                 sort_keys=True,ensure_ascii=False,indent=2))
