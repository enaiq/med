#!/usr/bin/env python3
"""Verify the recorded source/precedent ledger offline, without live searching."""
import json
import argparse
import re
from pathlib import Path
from urllib.parse import urlparse
def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--prior",default="prior.json")
    cli.add_argument("--sources",default="sources.json")
    cli.add_argument("--data",default="source-values.json")
    args=cli.parse_args()
    get=lambda name:json.loads(Path(name).read_text(encoding="utf-8"))
    p,s,d=get(args.prior),get(args.sources),get(args.data)
    base=p["baseline"]
    goodhash=lambda v:re.fullmatch("[0-9a-f]{64}",v) is not None
    assert goodhash(base["commit"]) and goodhash(base["tree_response_sha256"])
    assert base["recursive_path_rows"]==6708 and not base["truncated"]
    assert len(p["exact_index_terms"])==len(set(p["exact_index_terms"]))==15
    assert [v["rows"] for v in p["snapshots"]]==[500,418,26]
    assert all(goodhash(v["sha256"]) and not v["exact_identifiers"] for v in p["snapshots"])
    assert len(p["neighbors"])==len(set(v["path"] for v in p["neighbors"]))==13
    hit=[v for v in p["neighbors"] if v["detected_terms"]]
    assert len(hit)==1 and hit[0]["detected_terms"]==["10.1111/bju.14490"]
    assert all(goodhash(v["sha"]) and v["read_chars"]>0 for v in p["neighbors"])
    assert not p["casey_full_text_compare"]["exact_matches"]
    ids={a["id"] for a in s}
    assert len(ids)==len(s)
    assert {i for a in d.values() if isinstance(a,dict) for i in a["ids"]}<=ids
    for a in s:
        u=urlparse(a["official_url"])
        assert u.scheme=="https" and u.hostname and not u.fragment and not u.path.lower().endswith((".pdf",".docx",".zip"))
        assert a["source"] and a["location"]
    print(json.dumps({"baseline":base["commit"],"nearby_texts":len(p["neighbors"]),"exact_keys":15,
                      "nearby_existing_cited_article_matches":len(hit),
                      "public_sources":len(ids),"snapshot_rows":[v["rows"] for v in p["snapshots"]],
                      "prior_web_run":"recorded search scope only"},
                     ensure_ascii=False,sort_keys=True,indent=2))
if __name__=="__main__":
    main()
