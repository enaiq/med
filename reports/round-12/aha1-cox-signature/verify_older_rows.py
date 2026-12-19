#!/usr/bin/env python3
"""Recheck the bounded pre-2021 JATS candidate set in prior-checks.json."""
import argparse
import concurrent.futures
import hashlib
import json
import pathlib
import re
import urllib.request
import xml.etree.ElementTree as ET

HERE = pathlib.Path(__file__).resolve().parent
SIG = {"aha1": ("1.533", "1.303", "1.805"), "idh1": ("1.853", "1.561", "2.199"),
       "stage": ("22.682", "19.699", "26.117")}

def txt(node):
    return " ".join(" ".join(node.itertext()).split()) if node is not None else "unlabeled"

def locate(row, cache):
    p = cache / (row["pmcid"] + ".xml")
    if not p.is_file():
        request = urllib.request.Request(row["source"], headers={"User-Agent": "ResearchIntegrityCheck/1.0"})
        with urllib.request.urlopen(request, timeout=60) as response:
            b = response.read()
        if hashlib.sha256(b).hexdigest() != row["sha256"]:
            raise ValueError(f"Original archived bytes changed at {row['source']}")
        p.write_bytes(b)
    else:
        b = p.read_bytes()
    if hashlib.sha256(b).hexdigest() != row["sha256"]:
        raise ValueError(f"Original archived bytes mismatch at {p}.")
    tables = ET.fromstring(b).findall(".//table-wrap")
    n = sum(len(t.findall(".//tr")) for t in tables)
    results = {k: dict(same_row_any_order=0, consecutive_numeric=0, matches=[]) for k in SIG}
    for t in tables:
        for i, tr in enumerate(t.findall(".//tr"),1):
            vals = re.findall(r"(?<![\d.])\d+\.\d{3}(?![\d.])", txt(tr))
            for key,sig in SIG.items():
                if all(s in vals for s in sig):
                    results[key]["same_row_any_order"] += 1
                    if any(tuple(vals[j:j+3]) == sig for j in range(len(vals)-2)):
                        results[key]["consecutive_numeric"] += 1
                        results[key]["matches"].append({"table":txt(t.find("label")),"jats_row_no":i})
    assert n == row["number_of_jats_rows"]
    assert results == row["same_row_checks"]
    return [row["pmcid"], n, sum(v["consecutive_numeric"] for v in results.values())]

def main():
    a = argparse.ArgumentParser()
    a.add_argument("--cache", type=pathlib.Path, default=pathlib.Path(".audit-older"))
    args = a.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    ledger=json.loads((HERE/"prior-checks.json").read_text())["older_fulltext_check"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as threads:
        results=list(threads.map(lambda row: locate(row,args.cache),ledger["rows"]))
    print(json.dumps({"documents":len(results),"rows":sum(x[1] for x in results),
                      "full_triplet_matches":[r[0] for r in results if r[2]]},ensure_ascii=False))

if __name__ == "__main__":
    main()
