#!/usr/bin/env python3
"""Retrieve BioCode BT007330's public 0.1.0 archive using the provider's normal API."""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.parse
import urllib.request

HOST = "https://ngdc.cncb.ac.cn/biocode"
TOOL_ID = 7330
RELEASE_ID = 220
FILENAME = "integratedMTSCCA-main.zip"
SIZE = 4856524
SHA = "ceaa710cbf4c01af335172a4a0e6685520fc30f3866ec64798cd16364272b7a6"


def get_json(request):
    with urllib.request.urlopen(request, timeout=30) as f:
        return json.load(f)["result"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=Path(FILENAME))
    a = p.parse_args()
    release = next(
        r for r in get_json(f"{HOST}/api/tool/release/list/{TOOL_ID}") if r["id"] == RELEASE_ID
    )
    assert release["version"] == "0.1.0"
    assert any(f["name"] == FILENAME and int(f["size"]) == SIZE for f in release["fileList"])
    query = urllib.parse.urlencode({"filename": FILENAME, "tid": TOOL_ID, "rid": RELEASE_ID})
    token = get_json(urllib.request.Request(f"{HOST}/tool/generateFileToken?{query}", method="POST"))["token"]
    file_query = urllib.parse.urlencode({"tid": TOOL_ID, "rid": RELEASE_ID})
    url = f"{HOST}/tool/releases/downloadFile/{urllib.parse.quote(token, safe='')}?{file_query}"
    with urllib.request.urlopen(url, timeout=60) as f:
        blob = f.read(SIZE + 1)
    if len(blob) != SIZE or hashlib.sha256(blob).hexdigest() != SHA:
        raise ValueError("BioCode archive size or SHA-256 changed")
    a.output.write_bytes(blob)


if __name__ == "__main__":
    main()
