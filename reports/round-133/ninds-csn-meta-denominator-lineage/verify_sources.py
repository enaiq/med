#!/usr/bin/env python3
"""Offline cross-check of aggregate inputs and document names.
Optional: pass a local copy of the publisher's original Ma journal PDF."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlparse

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--ma-pdf",type=Path)
    args=parser.parse_args()
    base=Path(__file__).parent
    raw=(base/"inputs.json").read_bytes()
    raw_sources=(base/"sources.json").read_bytes()
    data=json.loads(raw)
    src=json.loads(raw_sources)
    docs={doc["id"]:doc for doc in src["documents"]}
    assert len(docs)==len(src["documents"])
    for doc in docs.values():
        assert re.fullmatch(r"10\.\d{4,9}/\S+",doc["doi"])
        for value in [doc["url"]]+([doc["parallel_landing"]] if "parallel_landing" in doc else []):
            u=urlparse(value)
            assert u.scheme=="https" and u.netloc and not re.search(r"\.(pdf|docx|xlsx)$",u.path,re.I)
    ma=data["china_meta"]
    rows=ma["ninds_rows"]
    for row in rows:
        assert row["source"] in docs and row["ref"] in [18,29,35,36,47,49]
        assert sum(row["cells"])==row["n"]
    assert sum(r["n"] for r in rows)==ma["sample_figure"]
    assert len(data["lin2016"]["profiles"])==4
    assert {r["target"] for r in data["oxford2013"]["source_table_rows"]}=={"any MCI","multi-domain MCI"}
    assert len(data["feng2021"]["figure_2b_profiles"])==3
    info={"check_type":"Offline transcription cross-links and archived print reference",
          "inputs_sha256":sha256(raw).hexdigest(),
          "sources_sha256":sha256(raw_sources).hexdigest(),
          "registered_aggregate_publications":list(docs),
          "checked_ma_study_rows":len(rows),
          "ma_study_rows_sum":ma["sample_figure"],
          "ma_original_issue_pdf_sha256":docs["ma2024"]["print_sha256"],
          "ma_original_issue_pdf_bytes":docs["ma2024"]["print_bytes"],
          "transcribed_lin_cutoffs":[r["cutoff"] for r in data["lin2016"]["profiles"]],
          "transcribed_feng_figure2b_cutoffs":[r["cutoff"] for r in data["feng2021"]["figure_2b_profiles"]]}
    if args.ma_pdf:
        b=args.ma_pdf.read_bytes()
        assert sha256(b).hexdigest()==info["ma_original_issue_pdf_sha256"]
        assert len(b)==info["ma_original_issue_pdf_bytes"]
        text=subprocess.run(["pdftotext","-layout","-","-"], input=b,
                            capture_output=True,check=True).stdout.decode("utf-8")
        for row in rows:
            lines=text.split("\f")[row["printed_page"]-4066].splitlines()
            tail=" ".join(str(k) for k in row["cells"])
            rates=" ".join("0"+p if p.startswith(".") else p for p in row["rates"])
            normalized=[re.sub(r"\s+"," ",line).strip() for line in lines]
            assert any(f"{tail} {rates}" in line for line in normalized),row
        assert "1 217" in text.split("\f")[4072-4066]
        for i in (4070,4071):
            assert re.search(r"真阳\s+真阴\s+假阴\s+真阴",text.split("\f")[i-4066])
    print(json.dumps(info,ensure_ascii=False,indent=2))

if __name__=="__main__":
    main()
