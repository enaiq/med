#!/usr/bin/env python3
"""Check the offline citation manifest and its numeric snapshot, not the live sources."""
from pathlib import Path
from urllib.parse import urlsplit
import json
import re

p=Path(__file__).resolve().parent
manifest=json.loads((p/"sources.json").read_text(encoding="utf-8"))
data=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
sources=manifest["sources"]
assert set(sources)=={"domestic","jarrott","fields","pilot","mother","fidelity","protocol","registry"}
assert re.fullmatch(r"[0-9a-f]{64}",manifest["repository_comparison_base"]["commit"])
hosts={"www.chinagp.net","journals.sagepub.com","doi.org","pubmed.ncbi.nlm.nih.gov",
       "pmc.ncbi.nlm.nih.gov","academic.oup.com","clinicaltrials.gov"}
for record in sources.values():
    for field in ("url","alternate"):
        if field in record:
            u=urlsplit(record[field])
            assert u.scheme=="https" and u.netloc in hosts
            assert not (u.query or u.fragment) and ".pdf" not in u.path.lower()
    assert record["anchors"]
    if "checked_public_version" in record:
        assert re.fullmatch(r"[0-9a-f]{64}",record["checked_public_version"]["sha256"])

mother=data["mother"]
fid=data["fidelity"]["table_4"]["rows"]
trial=data["trial_metadata"]
assert mother["table_3"]["adjusted_arm_rows"]["CES-D Total"][0]==["15.55","17.28","-1.62","1.13",".154"]
assert mother["attendance"]["rows"]["total_day_equivalents"]==["126.05","78.49","47.56","70.23","41.92","0.098"]
assert [r[0] for r in fid["CES-D"]]==[[102,"15.20"],[58,"13.86"],[23,"14.74"],[21,"19.58"]]
assert [r[3] for r in fid["Kingston"]]==[[70,"26.37"],[41,"26.12"],[14,"25.57"],[15,"28.73"]]
assert trial["current_registered_primary_outcomes"]==[["PCI",6],["PCI",12],["CES-D",6],["CES-D",12]]
assert trial["first_study_populations"]==[67,62]
assert "1054" in sources["domestic"]["anchors"][0] and "1056" in sources["domestic"]["anchors"][1]

print(json.dumps({"verification":"offline manifest and table-transcription consistency; original pages are identified in sources.json",
                  "original_sources":[[name, r.get("doi",r.get("registration")),len(r["anchors"])] for name,r in sources.items()],
                  "checks":{
                      "mother_adjusted":[*mother["table_3"]["adjusted_arm_rows"]["CES-D Total"][0][:3]],
                      "mother_attendance_p":[mother["attendance"]["summary_p"],mother["attendance"]["text_p"],mother["attendance"]["rows"]["total_day_equivalents"][-1]],
                      "fidelity_cesd_baseline":[r[0] for r in fid["CES-D"]],
                      "fidelity_kingston_12_month":[r[3] for r in fid["Kingston"]],
                      "domestic_printed_pages":[1054,1056],
                      "pilot_arm_totals":trial["first_study_populations"],
                      "registry_primary":trial["current_registered_primary_outcomes"]
                  }},ensure_ascii=False,indent=2))
