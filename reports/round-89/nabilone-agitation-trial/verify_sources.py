#!/usr/bin/env python3
"""Check precise static sources. Requires Python 3 & Poppler pdftotext."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--cache", type=Path, default=here.parent / "raw")
cache = parser.parse_args().cache
files = json.loads((here / "sources.json").read_text())["cached"]
checked = {}
for item in files:
    raw = (cache / item["file"]).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert len(raw) == item["bytes"] and digest == item["sha256"], item["file"]
    checked[item["file"]] = digest

def pdf(name, first, end=None):
    raw = subprocess.check_output(["pdftotext", "-f", str(first), "-l",
                                   str(end or first), "-raw", str(cache / name), "-"])
    return re.sub(r"t\s+\(", "t(", " ".join(raw.decode().replace("ﬁ", "fi").split()))

def must(txt, needles):
    for needle in needles:
        assert needle.lower() in txt.lower(), (needle, txt[:290])

t1 = pdf("herrmann.pdf",1,2)
t5 = pdf("herrmann.pdf",5)
t6 = pdf("herrmann.pdf",6)
t7 = pdf("herrmann.pdf",7)
t9 = pdf("herrmann.pdf",9)
must(t1, ["t(20.7)", "4.8", "t(33.7)", "0.041"])
must(t5, ["nine were terminated early", "five", "four"])
must(t6, ["t(13.2)", "3.6", "t(32.9)", "0.041"])
assert (t5+t6).count("t(32.9)") >= 2
must(t7, ["t(31.1)", "t(7.4)", "6.31", "8.51", "4.12"])
must(t9, ["Severe Adverse Events", "Total 5 4", "Total 31 14"])
must(pdf("cda-official.pdf",16), ["first treatment", "nabilone", "placebo"])
must(pdf("cda-official.pdf",19), ["81.6%", "36.8%", "0.05"])
must(pdf("cda-official.pdf",35), ["31/38", "14/38"])

registry = {}
for item in files:
    name = item["file"]
    if not re.match(r"NCT\d+\.json$", name):
        continue
    data = json.loads((cache / name).read_text())["protocolSection"]
    ident = data["identificationModule"]
    assert ident["nctId"] == name.split(".")[0]
    status = data["statusModule"]
    design = data["designModule"]
    registry[ident["nctId"]] = dict(title=ident["briefTitle"],
        conditions=data["conditionsModule"]["conditions"], phase=design.get("phases",[]),
        design=design["designInfo"]["interventionModel"],
        count=design["enrollmentInfo"], sponsor=data["sponsorCollaboratorsModule"]["leadSponsor"]["name"],
        completion=status.get("completionDateStruct"), last_update=status["lastUpdatePostDateStruct"]["date"])
assert registry["NCT02351882"]["design"] == "CROSSOVER"
assert registry["NCT03769896"]["phase"] == ["PHASE2"]
assert "parkinson" in registry["NCT03769896"]["title"].lower()
assert registry["NCT04516057"]["phase"] == ["PHASE3"]
assert "schizophrenia" in registry["NCT04738123"]["title"].lower()
for key in ("NCT05511363","NCT05397639"):
    assert "alzheimer" in " ".join(registry[key]["conditions"]).lower()
print(json.dumps(dict(cached_sha256=checked, registry=registry,
    pdf_layout_checks=["Herrmann pp1–2,5,6,7,9", "Canada pp16,19,35"],
    visual_figure_locator="Herrmann proof p6 Figure 1"), ensure_ascii=False, indent=2))
