"""Check frozen aggregate transcription and its coordinates, offline."""
import hashlib
import json
from pathlib import Path
from urllib.parse import urlparse

base=Path(__file__).resolve().parent
raw_i=(base/"inputs.json").read_bytes()
raw_p=(base/"sources.json").read_bytes()
raw_r=(base/"report-zh.md").read_bytes()
i=json.loads(raw_i)
p=json.loads(raw_p)
r=raw_r.decode("utf-8")
allowed={"www.cambridge.org","pmc.ncbi.nlm.nih.gov","www.chinagp.net","cjournal.hep.com.cn"}
covered=set()
records=[]
for s in p["sources"]:
    url=urlparse(s["landing"])
    assert url.scheme=="https" and url.netloc in allowed and not url.query and not url.fragment
    assert s["doi"] and s["landing"] in r
    pointers=[]
    for entry in s["locators"]:
        assert entry["location"] and entry["fields"]
        for key in entry["inputs"]:
            cur=i
            for token in key.split("/")[1:]:
                cur=cur[token]
            assert cur
            covered.add(key.split("/")[1])
            pointers.append(key)
    records.append({"id":s["id"],"doi":s["doi"],"locations":len(s["locators"]),"input_roots":pointers})
assert covered==set(i)
assert sum(i["yang"]["nc"])==627 and sum(i["yang"]["mci"])==278
assert i["liu"]["table5"]==[131,56,130,57]
assert i["li"]["metrics"]["n_positive"]==78 and i["li"]["metrics"]["n_negative"]==278
assert i["li"]["metrics"]["rows"][1][3]=="61.6"
assert i["xu"]["screen_rows"][0]==["GPCOG-dementia",74,"63.7","82.6"]
print(json.dumps({"input_sha256":hashlib.sha256(raw_i).hexdigest(),
                  "report_sha256":hashlib.sha256(raw_r).hexdigest(),
                  "source_map_sha256":hashlib.sha256(raw_p).hexdigest(),
                  "artifacts":"frozen transcription, not downloaded publisher bytes",
                  "records":records},ensure_ascii=False,indent=2,sort_keys=True))
