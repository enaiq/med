"""Offline checks of the bounded duplicate/previous-report manifest."""
from pathlib import Path
import argparse
import csv
import json

D = json.loads(Path(__file__).with_name("prior.json").read_text(encoding="utf-8"))


def check(base):
    assert D["repository"]["review_baseline"] == "2cf41d35fa09c95e135c69046dcfe955776cdb56457be2b0b68cb158ad46f950"
    assert (D["repository"]["tree_paths"],D["repository"]["blob_paths"],D["repository"]["truncated"]) == (6845,5757,False)
    assert len(D["repository"]["documents_read"])==8
    rows_out={}
    for name,record in D["bounded_snapshots"].items():
        assert len(record["matches"])==15 and set(record["matches"].values())=={0}
        if base:
            with (base/name).open(encoding="utf-8-sig",newline="") as f:
                rows=list(csv.DictReader(f))
            assert len(rows)==record["rows"]
            texts=[" ".join(str(x) for x in row.values()).casefold() for row in rows]
            calc={k:sum(k.casefold() in t for t in texts) for k in record["matches"]}
            assert calc==record["matches"]
        rows_out[name]=record["rows"]
    return {"status":"PASS","fixed_related_documents":8,"snapshots":rows_out,
            "scope":"snapshots directly replayed" if base else "manifest validated; use --snapshots to replay accessible public snapshots"}


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--snapshots",type=Path)
    opt=ap.parse_args()
    print(json.dumps(check(opt.snapshots),sort_keys=True,ensure_ascii=False))
