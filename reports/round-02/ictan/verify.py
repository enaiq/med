#!/usr/bin/env python3
"""Extract the study-design fields from the public protocol and analysis plan."""
import hashlib
import json
import sys
import urllib.request
import zipfile
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12391381.1/"
BASE = "41392_2025_2358_MOESM"
REG = "https://clinicaltrials.gov/api/v2/studies/NCT01996098"
N = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
FOLDER = Path(sys.argv[1]) if len(sys.argv) == 2 else None


def read(url, local):
    return (FOLDER / local).read_bytes() if FOLDER else urllib.request.urlopen(url, timeout=60).read()


def read_doc(number):
    url = f"{PMC}{BASE}{number}_ESM.docx"
    raw = read(url, f"{number}.docx")
    with zipfile.ZipFile(BytesIO(raw)) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    lines = ["".join(node.text or "" for node in p.findall(".//w:t", N))
             for p in doc.findall(".//w:p", N)]
    return raw, lines


def matching(lines, *needles):
    hits = [line for line in lines if all(needle.casefold() in line.casefold()
                                         for needle in needles)]
    assert hits, needles


protocol, p = read_doc(2)
sap, s = read_doc(3)
assert hashlib.sha256(protocol).hexdigest() == "8a6c8d188317997bc1ef55288f975fef0853f17ee43be6215c8227825c90d3e1"
assert hashlib.sha256(sap).hexdigest() == "29f77e4d6e41a8384c250c39162d70df36c8c0e5dc06ddfc8a8eff12bb297694"
matching(p, "Version Number: 3.0", "September 1, 2020")
matching(s, "Version: 3.0", "September 1, 2020")
matching(s, "Version 1.0", "October 15, 2013")
matching(s, "Approximately 318 patients")
matching(s, "(HR) of 0.6")
matching(p, "HR) of 0.76", "318", "198")
matching(p, "HR) of 0.6", "318", "198")
matching(s, "brain-metastasis-free survival (BMFS)", "was added")
matching(s, "BMFS is defined", "brain metastasis or death")
bmfs_formulas = [line for line in s if "Follow-up time for BMFS (days) =" in line]
assert bmfs_formulas and all("date of the last follow-up" in x and "date of death" not in x for x in bmfs_formulas)
matching(s, "Follow-up time for OS (days) =", "date of death")
reg_bytes = read(REG, "registry.json")
reg = json.loads(reg_bytes)["protocolSection"]
assert reg["identificationModule"]["nctId"] == "NCT01996098"
assert reg["designModule"]["enrollmentInfo"]["count"] == 251
assert [x["measure"] for x in reg["outcomesModule"]["primaryOutcomes"]] == ["Disease-Free Survival"]
secondary = [x["measure"] for x in reg["outcomesModule"]["secondaryOutcomes"]]
assert secondary == ["Overall Survival", "Number of Participants with Adverse Events", "Change from baseline in patient reported Lung Cancer Functional Assessment"]
print(json.dumps({
    "doi": "10.1038/s41392-025-02358-w",
    "analysis_plan": {"version": "3.0", "date": "2020-09-01", "protocol_sections": ["4", "7.1.2", "Appendix (changes)"]},
    "source_files": {"trial_protocol_sha256": hashlib.sha256(protocol).hexdigest(), "SAP_sha256": hashlib.sha256(sap).hexdigest(), "registry_sha256": hashlib.sha256(reg_bytes).hexdigest()},
    "BMFS": {"added_in_version_comparison": True, "events_in_definition": ["brain metastasis", "death"], "time_formula_date_choices": ["brain metastasis", "last follow-up"]},
    "DFS_design": {"original": {"sample_size": 477, "events": 363, "target_hr": 0.7}, "revised": {"sample_size": 318, "events": 198, "target_hr_in_plan_and_main_protocol": 0.60, "target_hr_in_protocol_revision_note_for_section_3.1": 0.76}},
    "registry": {"nct": "NCT01996098", "last_posted_date": reg["statusModule"]["lastUpdatePostDateStruct"]["date"],
                 "actual_enrollment": reg["designModule"]["enrollmentInfo"]["count"], "secondary_measures": secondary}
}, indent=2))
