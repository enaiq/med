#!/usr/bin/env python3
"""Check offline citation records and exact public aggregate field anchors."""
import json
import re
from pathlib import Path
from urllib.parse import urlsplit

p=Path(__file__).resolve().parent
src=json.loads((p/"sources.json").read_text(encoding="utf-8"))
data=json.loads((p/"inputs.json").read_text(encoding="utf-8"))
s=src["sources"]
assert set(s)=={"domestic","mother","mother_registry","extension","extension_registry","cost","hotline","fittc"}
assert re.fullmatch(r"[0-9a-f]{64}",src["repository_comparison_base"]["commit"])
hosts={"jamanetwork.com","pmc.ncbi.nlm.nih.gov","jfjhlzz.smmu.edu.cn","clinicaltrials.gov",
       "alz-journals.onlinelibrary.wiley.com","doi.org","scholars.duke.edu"}
for k,r in s.items():
    assert r["anchors"]
    for field in ("url","alternate"):
        if field in r:
            u=urlsplit(r[field])
            assert u.scheme=="https" and u.netloc in hosts and not u.fragment
            assert not u.query or (u.netloc=="clinicaltrials.gov" and u.query=="tab=results")
            assert not any(part in u.path.lower() for part in (".pdf",".jpg","/article/pdf/","download"))
    if "fingerprint" in r:
        assert re.fullmatch(r"[0-9a-f]{64}",r["fingerprint"]["sha256"])
        assert r["fingerprint"]["size_bytes"]>0

m=data["main_trial"]
r=data["current_registry_results"]["models"]
t=m["table2_treatment_effects"]["12"]
e=data["extension"]
assert s["mother"]["doi"] == m["doi"]
assert s["extension"]["doi"] == e["doi"]
assert s["mother_registry"]["id"] == m["registry"]
assert s["extension_registry"]["id"] == e["registry"]
assert s["domestic"]["doi"] == data["china"]["doi"]
assert t["Zarit-12"] == ["-1.90","-3.89","-0.08",".046"]
assert r["Zarit-12"]["effect"] == ["-1.902","-3.885","-0.080","0.07"]
assert t["Caregiver self-efficacy"] == ["0.64","0.14","1.41",".11"]
assert r["Caregiver self-efficacy"]["effect"] == [".635","-0.135","1.405","0.11"]
assert e["figure1_original_allocation_printed"] == {"usual_care":227,"care_ecosystem":527}
assert e["figure1_low_baseline_burden_excluded"] == {"usual_care":118,"care_ecosystem":230}
assert (data["china"]["citing_page"],data["china"]["reference_page"],data["china"]["reference_number"]) == (92,94,26)
print(json.dumps({
    "offline_scope":"Bi-directional checks of publication locator and numeric anchors; original publisher or trial registry links in sources.json",
    "sources":[[k,r.get("doi",r.get("id")),len(r["anchors"])] for k,r in s.items()],
    "mother_and_registered_zarit_12m":[t["Zarit-12"],r["Zarit-12"]["effect"]],
    "mother_and_registered_self_efficacy_12m":[t["Caregiver self-efficacy"],r["Caregiver self-efficacy"]["effect"]],
    "observed_figure_1_allocations":e["figure1_original_allocation_printed"],
    "domestic_source_anchors":{"publication_pages":[92,94],"care_ecosystem_reference_number":26}
},indent=2,ensure_ascii=False))
