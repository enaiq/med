#!/usr/bin/env python3
"""Offline comparison to independently transcribed source anchors."""
from pathlib import Path
import json
from urllib.parse import urlsplit

def local(k):
    return json.loads(Path(__file__).with_name(k).read_text(encoding="utf8"))

i,s=local("inputs.json"),local("sources.json")
A={a["id"]:a for a in s["sources"]}
allowed={"doi.org","pubmed.ncbi.nlm.nih.gov","hub.tmu.edu.tw","www.airitilibrary.com",
          "pmc.ncbi.nlm.nih.gov","cs.medjournals.cn","www.chictr.org.cn"}
for a in A.values():
    assert a["locators"]
    for k in ("entry","formal_record","institutional_record"):
        if k not in a:
            continue
        u=urlsplit(a[k])
        assert u.scheme=="https" and u.hostname in allowed and not u.fragment
        assert not u.query or (a["id"]=="chictr" and u.query=="proj=35020")
        assert not u.path.endswith((".pdf",".csv",".docx",".xlsx"))
for k,j in (("chen2015","chen_journal"),("wang_stroke","wang_stroke"),("wang_huzhou","huzhou_validation")):
    assert A[k]["doi"]==i[j]["doi"]
for k,j in (("chen2015","chen_journal"),("chen2013","chen_thesis")):
    a=A[k]["anchors"]
    z=i[j]
    for e in ("MCI","dementia"):
        r=z["thresholds"][e]
        assert a[e]==[r["threshold"],r["auc"],*r["metrics"]]
    if k=="chen2015":
        assert a["n"]==z["reported_n"]
    else:
        assert a["cohort"]==[z["reported_n"],z["clinical"],z["community"]]
w=i["wang_stroke"]
a=A["wang_stroke"]["anchors"]
assert a["flow"]==[w["screened"],w["analysed"]]
assert a["cite_chen"]==[w["cited_chen_number"],i["chen_journal"]["doi"]]
assert a["sex_rows"]==[[r[x] for x in ("n","mean","sd")] for r in w["total_partitions"]["sex"]["groups"]]
assert a["panels"]==[[t,len(y["groups"]),y["reported_f"],y["reported_p"]]
                       for t,y in w["total_partitions"].items()]
assert a["adjusted_education_p_star"]==[w["adjusted_education_p"],w["adjusted_education_star"],w["star_footnote_cutoff"]]
h=i["huzhou_validation"]
a=A["wang_huzhou"]["anchors"]
assert a["abstract_n"]==h["abstract_n"] and a["n_population"]==h["abstract_all_included_population"]
assert a["reported_chi_df"]==h["reported_chi_square_over_df"] and a["reported_rmsea"]==h["reported_rmsea"]
assert a["registration"]==h["registry"]==A["chictr"]["anchors"]["registry"]
assert h["registry_reference_label"]==A["chictr"]["anchors"]["reference"]
print(json.dumps({
    "public_landing_entries":len(A), "taipei_metric_rows_crosschecked":4,
    "changzhou_total_score_panels":len(w["total_partitions"]),
    "literal_changzhou_citation":A["wang_stroke"]["anchors"]["cite_chen"],
    "huzhou_exact_registry":a["registration"],
    "prior_check_pin":s["prior_check"]["fixed_baseline"]
},ensure_ascii=False,indent=2))
