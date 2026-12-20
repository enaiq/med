#!/usr/bin/env python3
"""Check the frozen public-aggregate package offline; source versions are identified by the manifest."""
import hashlib
import json
from pathlib import Path
from urllib.parse import urlsplit

here = Path(__file__).resolve().parent

def read_json(name):
    return json.loads((here / name).read_text(encoding="utf-8"))

manifest = read_json("sources.json")
data = read_json("inputs.json")
results = read_json("results.json")
src = manifest["sources"]

assert len({v["id"] for v in src}) == len(src) == 8
for source in src:
    assert source["edition"] and source["locators"]
    assert urlsplit(source["landing"]).scheme == "https"
    for fingerprint in source.get("local_public_fingerprints", []):
        assert len(fingerprint["sha256"]) == 64
        assert all(c in "0123456789abcdef" for c in fingerprint["sha256"])
        assert fingerprint["bytes"] > 0
assert len(data["farias"]["rows_ecog12"]) == len(data["farias"]["rows_ecog39"]) == 7
assert len(results["farias"]["roc_disease_spectrum_fingerprint"]) == 1
assert results["hanseeuw"]["cn_to_mci_progressor_n"] == 68
assert results["hanseeuw"]["cn_to_mci_progressors_low_high"] == [32, 36]
assert sum(not x["printed_t_compatible"] for x in results["hanseeuw"]["table6"]) == 2
assert sum(x["printed_absolute_t_compatible"] for x in results["hanseeuw"]["table6"]) == 12

names = ("report-zh.md", "inputs.json", "verify.py", "results.json", "sources.json", "verify_sources.py")
digest = {}
for name in names:
    b = (here / name).read_bytes()
    digest[name] = {"bytes": len(b), "sha256": hashlib.sha256(b).hexdigest()}
result = {"mode": "offline package integrity and marker checks", "manifest_source_ids": [s["id"] for s in src],
          "public_copy_fingerprints_declared": sum(len(s.get("local_public_fingerprints", [])) for s in src),
          "files": digest}
print(json.dumps(result, indent=2, ensure_ascii=False, sort_keys=True))
