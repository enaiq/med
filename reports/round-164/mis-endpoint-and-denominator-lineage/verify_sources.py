#!/usr/bin/env python3
"""Offline check of the recorded publication pointers and selected numerical anchors."""
import json
from decimal import Decimal
from pathlib import Path
from urllib.parse import urlsplit

def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))
i,s=read("inputs.json"),read("sources.json")
l,c,p,r=(i[x] for x in ("li2021","carnero2019","perez2005","review2026"))
a={x["id"]:x for x in s["sources"]}
hosts={"doi.org","pubmed.ncbi.nlm.nih.gov","www.imrpress.com","www-users.york.ac.uk","www.ncbi.nlm.nih.gov"}
for t in a.values():
    for key in ("entry","second_language_record","official_archive_issue","answer_entry"):
        if key not in t:
            continue
        u=urlsplit(t[key])
        assert u.scheme=="https" and u.hostname in hosts and not u.query and not u.fragment
        assert not u.path.endswith((".pdf",".doc",".xlsx",".csv",".docx"))
    assert t["locators"]
assert all(a[k]["doi"]==i[k]["doi"] for k in ("li2021","carnero2019","perez2005","review2026"))
assert a["li2021"]["anchors"]["citation"]==[l["cited_ref_number"],c["doi"]]
assert a["li2021"]["anchors"]["reported_target"]==l["endpoint_in_p928_and_p929"]
assert a["li2021"]["anchors"]["row"]==[str(l["cited_cut_point_print"]),l["cited_se_pct"],l["cited_sp_pct"]]
assert a["li2021"]["anchors"]["general_lt"]==l["rule_in_general_description_lt"]
u=a["carnero2019"]["anchors"]
assert [u["target"],u["n_all"],u["n_ci"],Decimal(u["mis_auc"])]==[
    c["published_reference_class"],c["total"],c["ci_count"],Decimal(c["mis_auc"])]
u=a["review2026"]["anchors"]
assert [u["ref"],u["threshold_le"],Decimal(u["sens"]),Decimal(u["spec"]),u["n"]]==[
    r["published_citation_number"],r["threshold_le"],Decimal(r["sensitivity"]),Decimal(r["specificity"]),r["reported_n"]]
u=a["perez2005"]["anchors"]
assert u["n"]==p["sample_n"]
for source_key,row in zip(("dementia","cognitive_deterioration"),p["published_rates"]):
    assert u[source_key]==[row["threshold_le"],row["sensitivity_pct"],row["specificity_pct"]]
y=i["york2007"]
assert a["york2007"]["anchors"]=={"thresholds":y["exercise_two_thresholds"],
    "q3_endpoint":y["exercise_both_rates_called"],"answer_direction":y["answer_claimed_positivity_direction_when_threshold_drops"]}
k=i["controls"]
assert a["ahrq2013"]["anchors"]=={
   "buschke":[k["buschke1999"][v] for v in ("total","ahrq_cutpoint","ahrq_sensitivity_pct","ahrq_specificity_pct")],
   "lipton":[k["lipton2003"][v] for v in ("ahrq_total","ahrq_at_cutpoint","reported_mis_t_matched_sensitivity_pct","reported_mis_t_specificity_pct")]
}
print(json.dumps({
  "source_entries":len(a),"domestic_print_anchor_count":len(a["li2021"]["locators"]),
  "primary_reference_target":a["carnero2019"]["anchors"]["target"],
  "independent_spanish_published_abstract_rows":len(p["published_rates"]),
  "positive_control_ids":["buschke1999","lipton2003","ahrq2013"],
  "prior_separate_institutional_text":"york2007",
  "prior_baseline":s["prior_check"]["fixed_baseline"]
},ensure_ascii=False,indent=2))
